#!/usr/bin/env Rscript
# =============================================================================
# Conditional independence analysis of GWAS lead variants using GCTA-COJO
#
# For each pre-selected lead variant, this script identifies other lead
# variants within +/- window_bp on the same chromosome and runs
# GCTA-COJO --cojo-cond to obtain a conditional p-value. Variants that
# remain significant after conditioning are retained as conditionally
# independent signals.
#
# Designed for both standalone use (Biowulf, local) and as the core of a
# DNAnexus app: all paths and binaries are CLI/env-configurable.
#
# Output layout under --workdir:
#   conditional.log.txt                          run log
#   status_breakdown.tsv                         status counts
#   conditional_independence_all.tsv             all results
#   conditional_independence_retained.tsv        cond_independent == TRUE
#   selected_excluded_from_cond.tsv              excluded inputs + reason
#   intermediates/                               per-chr .ma, per-SNP scratch
#   logs/                                        per-SNP GCTA stdout/stderr
#
# Run-isolation policy:
#   - Top-level output TSVs are removed at run start (default).
#   - intermediates/ and logs/ are removed at run start unless
#     --keepscratch is set. Note that --keepscratch only
#     preserves SCRATCH state for inspection; the top-level TSVs always
#     reflect the current run.
#   - --workdir is treated as RUN-EXCLUSIVE. A lockfile (.running.lock) is
#     written at start and removed at clean exit. Pointing two concurrent
#     runs at the same --workdir is unsupported and will fail loudly.
#
# Scratch footprint:
#   - intermediates/ accumulates ~3 small files per analyzed SNP (.cond.txt,
#     .extract.txt, .cma.cojo) plus PLINK and per-chromosome .ma scratch.
#   - logs/ accumulates one GCTA log per analyzed SNP.
#   - For a typical run of a few hundred SNPs this is small; for very large
#     jobs (thousands of SNPs) the inode count and disk use can be material.
#     After a successful run, `rm -rf <work_dir>/intermediates` is safe.
#     logs/ is worth keeping until you've reviewed any non-"ok" status rows.
#
# Notes:
#   - mclapply is Linux-only; on Windows the script falls back to serial
#     execution. Intended deployment target is Linux (Biowulf / DNAnexus).
#   - GCTA is invoked once per focal SNP. GCTA-COJO does not support batched
#     --cojo-cond with per-target conditioning sets, so per-SNP invocation
#     is fundamental; throughput is addressed via mclapply.
#   - The reference bfile must have unique SNP IDs for any analyzed variant.
#     If duplicates exist, fix upstream with e.g.
#       plink --bfile <input> --list-duplicate-vars suppress-first \
#             --make-bed --out <input>.dedup
#
# Example:
#   Rscript conditional_analysis_overall.R \
#       --selected  index_variants.tsv \
#       --sumstats  meta.tbl.Neff \
#       --ref       /path/to/merged_ref \
#       --workdir   ./cojo_out \
#       --threads   16
#
# Environment variables GCTA and PLINK override the default binary names.
# =============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(optparse)
  library(parallel)
})

# -----------------------------------------------------------------------------
# 1. Command-line arguments
# -----------------------------------------------------------------------------
option_list <- list(
  make_option("--selected",  type = "character", default = NULL,
              help = "TSV of index variants (cols: SNP, CHR, BP)"),
  make_option("--sumstats",  type = "character", default = NULL,
              help = "Summary statistics file"),
  make_option("--ref",       type = "character", default = NULL,
              help = "PLINK fileset prefix (.bed/.bim/.fam) for LD reference"),
  make_option("--workdir",   type = "character", default = NULL,
              help = "Working directory for intermediate and output files"),

  make_option("--gcta",      type = "character",
              default = Sys.getenv("GCTA",  unset = "gcta64"),
              help = "GCTA binary [default: %default; env GCTA]"),
  make_option("--plink",     type = "character",
              default = Sys.getenv("PLINK", unset = "plink"),
              help = "PLINK 1.9 binary [default: %default; env PLINK]"),

  make_option("--window",    type = "double",  default = 2e6,
              help = "Window around focal variant in bp [default: %default]"),
  make_option("--pthresh",   type = "double",  default = 1e-6,
              help = "Conditional p-value threshold [default: %default]"),
  make_option("--maxmiss",   type = "double",  default = 0.1,
              help = "Max F_MISS for conditioning SNPs (in [0,1]) [default: %default]"),
  make_option("--threads",   type = "integer", default = 1L,
              help = "Parallel workers (mclapply) [default: %default]"),
  make_option("--keepscratch", action = "store_true", default = FALSE,
              help = "Preserve intermediates/ and logs/ from a prior run for inspection. Top-level TSVs are still cleared at start."),

  # Sumstats column mapping (defaults match METAL output with Neff)
  make_option("--colsnp",  type = "character", default = "MarkerName"),
  make_option("--cola1",   type = "character", default = "Allele1"),
  make_option("--cola2",   type = "character", default = "Allele2"),
  make_option("--colfreq", type = "character", default = "Freq1"),
  make_option("--colb",    type = "character", default = "Effect"),
  make_option("--colse",   type = "character", default = "StdErr"),
  make_option("--colp",    type = "character", default = "P-value"),
  make_option("--coln",    type = "character", default = "Neff"),
  make_option("--colchr",  type = "character", default = "Chromosome"),
  make_option("--colbp",   type = "character", default = "Position")
)

opt <- parse_args(OptionParser(option_list = option_list))

required_args <- c("selected", "sumstats", "ref", "workdir")
missing_args  <- required_args[vapply(required_args,
                                      function(x) is.null(opt[[x]]),
                                      logical(1))]
if (length(missing_args) > 0) {
  stop("Missing required arguments: ",
       paste0("--", missing_args, collapse = ", "))
}

if (!is.finite(opt$window)  || opt$window  <= 0)
  stop("--window must be a positive number; got ", opt$window)
if (!is.finite(opt$maxmiss) || opt$maxmiss < 0 || opt$maxmiss > 1)
  stop("--maxmiss must be in [0, 1]; got ", opt$maxmiss)
if (!is.finite(opt$pthresh) || opt$pthresh <= 0 || opt$pthresh >= 1)
  stop("--pthresh must be in (0, 1); got ", opt$pthresh)
if (is.na(opt$threads) || opt$threads < 1L)
  stop("--threads must be a positive integer; got ", opt$threads)

for (f in c(opt$selected, opt$sumstats,
            paste0(opt$ref, c(".bed", ".bim", ".fam")))) {
  if (!file.exists(f)) stop("Input file not found: ", f)
}

# -----------------------------------------------------------------------------
# 2. Working-directory layout: clear stale state from any prior run
# -----------------------------------------------------------------------------
dir.create(opt$workdir, showWarnings = FALSE, recursive = TRUE)

# Lockfile to detect concurrent runs against the same --workdir (review item
# 4, this round). work_dir is treated as run-exclusive: top-level outputs,
# intermediates/, and logs/ all assume one writer. The lockfile fails fast
# instead of producing silently-corrupt outputs from interleaved writes.
# Stale lockfiles after a hard crash (kill -9, segfault) must be removed
# manually -- the message tells the user where.
lockfile <- file.path(opt$workdir, ".running.lock")
if (file.exists(lockfile)) {
  existing <- tryCatch(readLines(lockfile, warn = FALSE),
                       error = function(e) "(unreadable)")
  stop("Another run appears to be using ", opt$workdir,
       ".\nLock file: ", lockfile,
       "\nContents:\n  ", paste(existing, collapse = "\n  "),
       "\nIf this is stale (previous run crashed), remove it manually and rerun.")
}
writeLines(c(sprintf("pid=%d",     Sys.getpid()),
             sprintf("started=%s", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
             sprintf("host=%s",    Sys.info()[["nodename"]]),
             sprintf("user=%s",    Sys.info()[["user"]])),
           lockfile)
on.exit(if (file.exists(lockfile)) file.remove(lockfile), add = TRUE)

inter_dir <- file.path(opt$workdir, "intermediates")
log_dir   <- file.path(opt$workdir, "logs")

clean_dir <- function(d) {
  if (dir.exists(d)) unlink(d, recursive = TRUE)
  dir.create(d, recursive = TRUE)
}
if (!opt$keepscratch) {
  clean_dir(inter_dir)
  clean_dir(log_dir)
} else {
  dir.create(inter_dir, showWarnings = FALSE, recursive = TRUE)
  dir.create(log_dir,   showWarnings = FALSE, recursive = TRUE)
}

top_level_outputs <- c("status_breakdown.tsv",
                       "conditional_independence_all.tsv",
                       "conditional_independence_retained.tsv",
                       "selected_excluded_from_cond.tsv",
                       "coordinate_mismatch.tsv",
                       "allele_mismatch.tsv")
for (f in file.path(opt$workdir, top_level_outputs)) {
  if (file.exists(f)) file.remove(f)
}

# -----------------------------------------------------------------------------
# 3. Logger
# -----------------------------------------------------------------------------
main_log <- file.path(opt$workdir, "conditional.log.txt")
cat("", file = main_log)

log_msg <- function(...) {
  msg <- paste0(format(Sys.time(), "[%Y-%m-%d %H:%M:%S] "), ..., "\n")
  cat(msg)
  cat(msg, file = main_log, append = TRUE)
}
log_block <- function(label, content_text) {
  cat("\n--- ", label, " ---\n", content_text, "\n",
      "--- end ", label, " ---\n\n",
      sep = "", file = main_log, append = TRUE)
}

log_msg("Conditional COJO analysis starting")
log_msg("workdir:  ", opt$workdir)
log_msg("GCTA:     ", opt$gcta)
log_msg("PLINK:    ", opt$plink)
log_msg("window: ",       opt$window,
        "  pthresh: ",    opt$pthresh,
        "  maxmiss: ",    opt$maxmiss,
        "  threads: ",    opt$threads,
        "  keepscratch: ", opt$keepscratch)

# Minimal preflight: confirm each binary can be located and is executable.
# We do NOT actually run the binaries here -- different tools react
# differently to --version (GCTA, for instance, has no --version flag and
# exits with an error), and trying to normalize that across tools created
# false negatives. Sys.which() handles both bare names (PATH lookup) and
# absolute paths, returning "" if the file isn't found or isn't executable.
# The real correctness checks happen later: PLINK's .lmiss output is
# verified, and per-SNP GCTA exit status and output files are checked.
preflight_binary <- function(bin, name) {
  resolved <- Sys.which(bin)[[1]]
  if (resolved == "" || !file.exists(resolved)) {
    stop(name, " binary not found or not executable: '", bin, "'\n",
         "Set --", tolower(name), " or env ", toupper(name),
         " to a working executable, or ensure it is on PATH.")
  }
  resolved
}
log_msg("GCTA:  ", preflight_binary(opt$gcta,  "GCTA"))
log_msg("PLINK: ", preflight_binary(opt$plink, "PLINK"))
log_msg("R: ", R.version.string)
log_block("sessionInfo()",
          paste(capture.output(sessionInfo()), collapse = "\n"))

# -----------------------------------------------------------------------------
# 4. Helpers
# -----------------------------------------------------------------------------
normalize_chr <- function(x, strict = TRUE) {
  x <- as.character(x)
  x <- gsub("^chr", "", x, ignore.case = TRUE)
  x <- ifelse(toupper(x) == "X", "23", x)
  out <- suppressWarnings(as.integer(x))
  # Enforce a strict whitelist: 1..22 autosomes and 23 (X). This rejects
  # not just textual Y/MT/PAR but also PLINK's numeric encoding 24=Y,
  # 25=XY/PAR, 26=MT, plus 0 (unmapped), negatives, and other out-of-range
  # values that as.integer() would otherwise admit silently.
  out_in_range <- !is.na(out) & out >= 1L & out <= 23L
  out[!out_in_range] <- NA_integer_
  bad <- unique(x[is.na(out)])
  if (strict && length(bad) > 0) {
    stop("Unrecognized or unsupported chromosome value(s): ",
         paste(bad, collapse = ", "),
         ". Only autosomes (1-22) and X are supported in --selected.")
  }
  out
}

sanitize_id <- function(x) gsub("[^A-Za-z0-9._-]", "_", x)

# Strict integer-position validator (review item 2). Requires non-NA,
# non-fractional, positive, within int32. Returns integer vector or stops.
# When `lenient_idx` is supplied, those rows are allowed to be invalid (used
# for sumstats: rows with bad BP that don't correspond to analyzed SNPs are
# dropped instead of fatal).
validate_bp_integer <- function(raw, src_label, lenient_mask = NULL) {
  bp_dbl    <- suppressWarnings(as.numeric(raw))
  invalid   <- is.na(bp_dbl) | bp_dbl <= 0 | bp_dbl != trunc(bp_dbl) |
               bp_dbl > .Machine$integer.max
  if (!is.null(lenient_mask)) {
    fatal_rows <- which(invalid & !lenient_mask)
  } else {
    fatal_rows <- which(invalid)
  }
  if (length(fatal_rows) > 0) {
    stop("Invalid BP value(s) in ", src_label,
         " (NA, non-numeric, non-positive, fractional, or > 2^31-1) at row(s): ",
         paste(head(fatal_rows, 5), collapse = ", "),
         "; example raw value(s): '",
         paste(head(as.character(raw)[fatal_rows], 5), collapse = "', '"),
         "'.")
  }
  list(bp_int = ifelse(invalid, NA_integer_, as.integer(bp_dbl)),
       invalid = invalid)
}

# In-memory dedup with identity check. Used for SUMSTATS only -- the in-memory
# table is what gets written to chr*.ma and read by GCTA, so dedup here is
# real. Not used for ref_bim, where the binary bfile is the source of truth.
check_dup_identity_and_dedup <- function(dt, analyzed_snps, value_cols, src_label) {
  dup_ids <- unique(dt$SNP[duplicated(dt$SNP)])
  if (length(dup_ids) == 0) return(dt)

  analyzed_dups <- intersect(dup_ids, analyzed_snps)
  if (length(analyzed_dups) > 0) {
    sub <- dt[SNP %in% analyzed_dups, c("SNP", value_cols), with = FALSE]
    sub[, .__fp := do.call(paste, c(.SD, sep = "\x1f")),
        .SDcols = value_cols]
    conflict_summary <- sub[, .(n_unique = uniqueN(.__fp)), by = SNP]
    conflicting <- conflict_summary[n_unique > 1, SNP]
    if (length(conflicting) > 0) {
      preview <- paste(capture.output(
        print(dt[SNP %in% conflicting,
                 c("SNP", value_cols), with = FALSE][order(SNP)][1:min(20, .N)])
      ), collapse = "\n")
      log_block(paste0(src_label, ": conflicting duplicate rows"), preview)
      stop("FATAL: ", length(conflicting),
           " analyzed SNP(s) have duplicate rows in ", src_label,
           " with conflicting values. See ", main_log, ".")
    }
    log_msg(src_label, ": ", length(analyzed_dups),
            " analyzed SNPs have identical-duplicate rows; deduplicating.")
  }

  non_analyzed_dups <- setdiff(dup_ids, analyzed_snps)
  if (length(non_analyzed_dups) > 0) {
    log_msg(src_label, ": ", length(non_analyzed_dups),
            " other duplicated SNP IDs are not in the analyzed set; ",
            "deduplicating without identity check.")
  }
  dt[!duplicated(SNP)]
}

# Atomic writer (review item 6): write to a temp path, then rename. On POSIX
# rename within the same filesystem is atomic, so a crash mid-write cannot
# leave a partial file under the final name.
write_atomic <- function(x, dest, sep = "\t", ...) {
  tmp <- paste0(dest, ".tmp.", Sys.getpid())
  fwrite(x, tmp, sep = sep, ...)
  if (!file.rename(tmp, dest)) {
    file.remove(tmp)
    stop("Atomic rename failed: ", tmp, " -> ", dest)
  }
  invisible(dest)
}

# -----------------------------------------------------------------------------
# 5. Load selected index variants
# -----------------------------------------------------------------------------
selected <- fread(opt$selected)
stopifnot("--selected file must contain SNP, CHR, BP columns" =
            all(c("SNP", "CHR", "BP") %in% names(selected)))

selected[, CHR := normalize_chr(CHR, strict = TRUE)]
bp_chk <- validate_bp_integer(selected$BP, "--selected")
selected[, BP := bp_chk$bp_int]

dup_sel <- selected$SNP[duplicated(selected$SNP)]
if (length(dup_sel) > 0) {
  stop("Duplicate SNP IDs in --selected: ",
       paste(head(unique(dup_sel), 5), collapse = ", "),
       if (length(unique(dup_sel)) > 5) " ..." else "")
}
log_msg("Selected index variants: ", nrow(selected))

exclusion_log <- list()

# -----------------------------------------------------------------------------
# 6. Load LD reference .bim, restrict selected, strict bfile-dedup check
#    (review item 1)
# -----------------------------------------------------------------------------
ref_bim <- fread(paste0(opt$ref, ".bim"), header = FALSE,
                 col.names = c("CHR_BIM", "SNP", "CM", "BP_BIM", "A1", "A2"))
ref_bim[, CHR_BIM := normalize_chr(CHR_BIM, strict = FALSE)]
n_ref_unrec <- sum(is.na(ref_bim$CHR_BIM))
if (n_ref_unrec > 0) {
  log_msg("Reference .bim: dropping ", n_ref_unrec,
          " rows on unsupported chromosomes (Y/MT/PAR/other).")
  ref_bim <- ref_bim[!is.na(CHR_BIM)]
}

selected[, in_ref := SNP %in% ref_bim$SNP]
log_msg("In LD reference:     ", sum( selected$in_ref))
log_msg("Missing from LD ref: ", sum(!selected$in_ref))

exclusion_log$not_in_ld_reference <-
  selected[in_ref == FALSE, .(SNP, CHR, BP, reason = "not_in_ld_reference")]

selected_ref <- selected[in_ref == TRUE]

# Strict: any analyzed SNP duplicated in the bim is fatal. We do NOT
# dedup ref_bim in memory because the actual .bed/.bim/.fam files are
# what GCTA and PLINK read, so an in-memory dedup would be misleading.
ref_dup_all         <- unique(ref_bim$SNP[duplicated(ref_bim$SNP)])
ref_dup_in_analyzed <- intersect(ref_dup_all, selected_ref$SNP)
if (length(ref_dup_in_analyzed) > 0) {
  preview <- paste(capture.output(
    print(ref_bim[SNP %in% head(ref_dup_in_analyzed, 10)][order(SNP)])
  ), collapse = "\n")
  log_block("reference .bim duplicates among analyzed SNPs", preview)
  log_msg("FATAL: ", length(ref_dup_in_analyzed),
          " analyzed SNP(s) duplicated in reference .bim.")
  stop("Reference bfile has duplicate IDs for ", length(ref_dup_in_analyzed),
       " analyzed SNP(s). The actual .bed/.bim/.fam files contain ambiguous ",
       "records that PLINK --missing and GCTA --extract will resolve in ",
       "order-dependent ways. Resolve upstream, e.g.:\n",
       "  plink --bfile <input> --list-duplicate-vars suppress-first \\\n",
       "        --make-bed --out <input>.dedup\n",
       "and re-run with --ref <input>.dedup.\n",
       "See ", main_log, " for the offending rows.")
}
if (length(ref_dup_all) > 0) {
  log_msg("Note: reference .bim has ", length(ref_dup_all),
          " duplicated SNP IDs (all outside the analyzed set after the check above).")
}

# Validate ref BP for analyzed SNPs (review item 2). The bim format usually
# parses cleanly via fread, but we don't trust it on file.
ref_bim_analyzed <- ref_bim[SNP %in% selected_ref$SNP]
bp_chk_ref <- validate_bp_integer(ref_bim_analyzed$BP_BIM, "reference .bim (analyzed SNPs)")
# (We don't need to write the result back; we just need to know it's valid.)

# -----------------------------------------------------------------------------
# 7. Load sumstats: column validation, numeric coercion, range/BP checks,
#    chromosome filtering, NA cleanup, deferred dup-identity check
# -----------------------------------------------------------------------------
ss <- fread(opt$sumstats)

ss_cols <- c(opt$colsnp, opt$cola1, opt$cola2, opt$colfreq, opt$colb,
             opt$colse, opt$colp,  opt$coln,  opt$colchr,  opt$colbp)
missing_ss_cols <- setdiff(ss_cols, names(ss))
if (length(missing_ss_cols) > 0) {
  stop("Sumstats file is missing required columns: ",
       paste(missing_ss_cols, collapse = ", "),
       "\nFound columns: ", paste(names(ss), collapse = ", "))
}

ma <- data.table(
  SNP  = ss[[opt$colsnp]],
  A1   = ss[[opt$cola1]],
  A2   = ss[[opt$cola2]],
  freq = suppressWarnings(as.numeric(ss[[opt$colfreq]])),
  b    = suppressWarnings(as.numeric(ss[[opt$colb]])),
  se   = suppressWarnings(as.numeric(ss[[opt$colse]])),
  p    = suppressWarnings(as.numeric(ss[[opt$colp]])),
  N    = suppressWarnings(as.numeric(ss[[opt$coln]])),
  CHR  = ss[[opt$colchr]],
  BP   = ss[[opt$colbp]]
)
rm(ss); invisible(gc(verbose = FALSE))

ma[, CHR := normalize_chr(CHR, strict = FALSE)]
n_ma_unrec <- sum(is.na(ma$CHR))
if (n_ma_unrec > 0) {
  log_msg("Sumstats: dropping ", n_ma_unrec,
          " rows on unsupported chromosomes (Y/MT/PAR/other).")
  ma <- ma[!is.na(CHR)]
}

# BP validation. Strict for any sumstats row whose SNP is in our analyzed
# set; lenient (drop with a count) for the rest. (review item 2)
analyzed_mask <- ma$SNP %in% selected_ref$SNP
bp_chk_ma <- validate_bp_integer(ma$BP, "sumstats",
                                 lenient_mask = !analyzed_mask)
n_bp_invalid_nonanalyzed <- sum(bp_chk_ma$invalid)
if (n_bp_invalid_nonanalyzed > 0) {
  log_msg("Sumstats: dropping ", n_bp_invalid_nonanalyzed,
          " rows with invalid BP (non-analyzed SNPs).")
}
ma[, BP := bp_chk_ma$bp_int]
ma <- ma[!is.na(BP)]

# Numeric range checks: turn out-of-range values into NA so na.omit drops
# them with a traceable count. (review item 3 of the previous round)
n_freq_bad <- sum(!is.na(ma$freq) & (ma$freq < 0 | ma$freq > 1))
n_se_bad   <- sum(!is.na(ma$se)   & (ma$se   <= 0 | !is.finite(ma$se)))
n_N_bad    <- sum(!is.na(ma$N)    & (ma$N    <= 0 | !is.finite(ma$N)))
n_b_bad    <- sum(!is.na(ma$b)    & !is.finite(ma$b))
n_p_bad    <- sum(!is.na(ma$p)    & (ma$p < 0 | ma$p > 1 | !is.finite(ma$p)))
total_bad  <- n_freq_bad + n_se_bad + n_N_bad + n_b_bad + n_p_bad
if (total_bad > 0) {
  log_msg("Setting out-of-range numeric values to NA: ",
          "freq_outside_0_1=",  n_freq_bad,
          ", se_nonpos_or_inf=", n_se_bad,
          ", N_nonpos_or_inf=",  n_N_bad,
          ", b_nonfinite=",      n_b_bad,
          ", p_outside_0_1=",    n_p_bad)
  ma[freq < 0 | freq > 1,                       freq := NA_real_]
  ma[se   <= 0 | !is.finite(se),                se   := NA_real_]
  ma[N    <= 0 | !is.finite(N),                 N    := NA_real_]
  ma[!is.finite(b),                             b    := NA_real_]
  ma[p < 0 | p > 1 | !is.finite(p),             p    := NA_real_]
}

required_cols <- c("SNP", "A1", "A2", "freq", "b", "se", "p", "N")
n_before  <- nrow(ma)
ma        <- na.omit(ma, cols = required_cols)
n_dropped <- n_before - nrow(ma)
if (n_dropped > 0) {
  log_msg("Dropped ", n_dropped, " sumstats rows with NA in required fields ",
          "(", round(100 * n_dropped / n_before, 2), "%).")
}

not_in_ss <- selected_ref[!SNP %in% ma$SNP]
if (nrow(not_in_ss) > 0) {
  log_msg(nrow(not_in_ss), " selected variants are absent from sumstats ",
          "(after chromosome / BP / NA / range cleanup).")
  exclusion_log$not_in_sumstats <-
    not_in_ss[, .(SNP, CHR, BP, reason = "not_in_sumstats")]
}
selected_ref <- selected_ref[SNP %in% ma$SNP]

ma <- check_dup_identity_and_dedup(
  ma, selected_ref$SNP,
  value_cols = c("CHR", "BP", "A1", "A2", "freq", "b", "se", "p", "N"),
  src_label  = "sumstats"
)

# Coordinate concordance: selected vs sumstats vs reference. With strict BP
# validation upstream, malformed positions can no longer reach this step.
log_msg("Checking CHR/BP concordance across selected, sumstats, and reference...")
sel_k <- selected_ref[, .(SNP, sel_CHR = CHR, sel_BP = BP)]
ma_k  <- ma[SNP %in% selected_ref$SNP, .(SNP, ma_CHR = CHR, ma_BP = BP)]
ref_k <- ref_bim[SNP %in% selected_ref$SNP,
                 .(SNP, ref_CHR = CHR_BIM, ref_BP = BP_BIM)]
concord <- Reduce(function(a, b) merge(a, b, by = "SNP", all.x = FALSE),
                  list(sel_k, ma_k, ref_k))
mismatch <- concord[sel_CHR != ma_CHR | sel_CHR != ref_CHR |
                    sel_BP  != ma_BP  | sel_BP  != ref_BP]
if (nrow(mismatch) > 0) {
  log_msg("FATAL: ", nrow(mismatch),
          " selected variants have CHR/BP mismatch across files.")
  preview <- paste(capture.output(print(head(mismatch, 10))), collapse = "\n")
  log_block("coordinate_mismatch preview (first 10)", preview)
  print(head(mismatch, 10))
  write_atomic(mismatch, file.path(opt$workdir, "coordinate_mismatch.tsv"))
  stop("Coordinate concordance check failed. ",
       "See coordinate_mismatch.tsv. Likely cause: genome-build mismatch ",
       "or rsID reuse across files.")
}
log_msg("Concordance check passed for ", nrow(concord), " variants.")

# Allele concordance (review item 3, this round). Compares (A1, A2) between
# sumstats and reference for analyzed SNPs as unordered sets, so that strand-
# preserving allele-order swaps (which COJO handles internally) are treated
# as matches. A mismatch on the unordered set means rsID reuse, wrong
# reference panel, or a strand-flipped non-palindromic SNP -- all real bugs.
# Palindromic A/T or G/C SNPs are noted but not blocked: their strand cannot
# be inferred from alleles alone, and the user may have done their own QC.
log_msg("Checking allele concordance between sumstats and reference for analyzed SNPs...")
allele_chk <- merge(
  ma[SNP %in% selected_ref$SNP,
     .(SNP, ma_A1 = toupper(A1), ma_A2 = toupper(A2))],
  ref_bim[SNP %in% selected_ref$SNP,
          .(SNP, ref_A1 = toupper(A1), ref_A2 = toupper(A2))],
  by = "SNP"
)
allele_chk[, alleles_match :=
             (ma_A1 == ref_A1 & ma_A2 == ref_A2) |
             (ma_A1 == ref_A2 & ma_A2 == ref_A1)]
allele_mismatch <- allele_chk[alleles_match == FALSE]
if (nrow(allele_mismatch) > 0) {
  preview <- paste(capture.output(print(head(allele_mismatch, 10))),
                   collapse = "\n")
  log_block("allele_mismatch preview (first 10)", preview)
  log_msg("FATAL: ", nrow(allele_mismatch),
          " analyzed SNP(s) have non-matching alleles between sumstats and reference.")
  print(head(allele_mismatch, 10))
  write_atomic(allele_mismatch,
               file.path(opt$workdir, "allele_mismatch.tsv"))
  stop("Allele concordance check failed for ", nrow(allele_mismatch),
       " analyzed SNP(s). See allele_mismatch.tsv. ",
       "Likely cause: rsID reuse across builds, strand flip on a non-",
       "palindromic SNP, or wrong reference panel.")
}
n_palindromic <- allele_chk[, sum(
  paste(ma_A1, ma_A2) %in% c("A T", "T A", "G C", "C G")
)]
if (n_palindromic > 0) {
  log_msg("Note: ", n_palindromic, " of ", nrow(allele_chk),
          " analyzed SNPs have palindromic alleles (A/T or G/C); ",
          "strand alignment cannot be verified from alleles alone.")
}
log_msg("Allele concordance check passed for ", nrow(allele_chk), " variants.")

selected_ref[, SNP_safe := sanitize_id(SNP)]
dup_safe <- selected_ref$SNP_safe[duplicated(selected_ref$SNP_safe)]
if (length(dup_safe) > 0) {
  ex <- selected_ref[SNP_safe %in% dup_safe, .(SNP, SNP_safe)][order(SNP_safe)]
  print(head(ex, 10))
  stop("Sanitized SNP IDs are not unique (filename collision risk). ",
       "First example(s) above. Consider cleaner SNP IDs upstream.")
}

# Path-length safety (review item 7): per-SNP file basenames combine
# SNP_safe with suffixes like .extract.txt and .cma.cojo. NAME_MAX is 255 on
# most filesystems; cap SNP_safe well below that.
MAX_SNP_NAME_LEN <- 200L
too_long <- selected_ref$SNP_safe[nchar(selected_ref$SNP_safe) > MAX_SNP_NAME_LEN]
if (length(too_long) > 0) {
  stop(length(too_long), " sanitized SNP ID(s) exceed ", MAX_SNP_NAME_LEN,
       " characters and would create unsafe filenames. Examples: ",
       paste(head(too_long, 3), collapse = ", "))
}

setkey(ma, CHR)
log_msg("Variants in LD reference AND sumstats AND coord-concordant: ",
        nrow(selected_ref))
if (nrow(selected_ref) == 0) {
  stop("No variants remain after filtering; nothing to do.")
}

# -----------------------------------------------------------------------------
# 8. PRECOMPUTE: PLINK missingness on the full reference
# -----------------------------------------------------------------------------
log_msg("Precomputing reference panel missingness with PLINK...")
miss_prefix <- file.path(inter_dir, "ref_missing")
miss_log    <- file.path(log_dir,   "ref_missing.log")

status <- system2(
  opt$plink,
  args = c("--bfile",   opt$ref,
           "--missing",
           "--out",     miss_prefix),
  stdout = miss_log, stderr = miss_log
)
if (status != 0) {
  stop("PLINK --missing failed (exit ", status, "). See ", miss_log)
}
lmiss_file <- paste0(miss_prefix, ".lmiss")
if (!file.exists(lmiss_file)) {
  stop("Expected PLINK output not found: ", lmiss_file)
}
fmiss <- fread(lmiss_file)
setnames(fmiss, trimws(names(fmiss)))
stopifnot("PLINK .lmiss missing F_MISS column" = "F_MISS" %in% names(fmiss))
fmiss <- fmiss[, .(SNP, F_MISS)]
# Belt-and-braces: after the strict bfile-dedup check above, .lmiss should
# have at most one row per analyzed SNP. Verify and dedup non-analyzed rows.
fmiss_dups <- unique(fmiss$SNP[duplicated(fmiss$SNP)])
if (length(intersect(fmiss_dups, selected_ref$SNP)) > 0) {
  stop("PLINK .lmiss has duplicate rows for analyzed SNPs despite the ",
       "bfile dedup check; this should not happen. See ", lmiss_file)
}
if (length(fmiss_dups) > 0) fmiss <- fmiss[!duplicated(SNP)]
setkey(fmiss, SNP)
log_msg("Reference variants with missingness data: ", nrow(fmiss))

# -----------------------------------------------------------------------------
# 9. PRECOMPUTE: per-chromosome .ma files (always overwritten)
# -----------------------------------------------------------------------------
log_msg("Writing per-chromosome .ma files...")
chrs_used    <- sort(unique(selected_ref$CHR))
chr_ma_paths <- setNames(
  vapply(chrs_used,
         function(ch) file.path(inter_dir, sprintf("chr%d.ma", ch)),
         character(1)),
  as.character(chrs_used)
)
for (ch in chrs_used) {
  fwrite(ma[.(ch), .(SNP, A1, A2, freq, b, se, p, N)],
         chr_ma_paths[[as.character(ch)]],
         sep = "\t", quote = FALSE)
}

selected_by_chr <- split(selected_ref, by = "CHR", keep.by = TRUE)

# -----------------------------------------------------------------------------
# 10. Per-focal-SNP worker
# -----------------------------------------------------------------------------
run_cojo_cond <- function(focal_snp, focal_snp_safe, focal_chr, focal_bp,
                          selected_chr, ma_chr,
                          chr_ma_file, fmiss,
                          gcta_bin, ref_prefix,
                          inter_dir, log_dir,
                          window_bp, max_f_miss) {

  make_row <- function(n_cond  = NA_integer_,
                       n_after = NA_integer_,
                       p_marg  = NA_real_,
                       p_c     = NA_real_,
                       status  = "") {
    data.table(SNP = focal_snp, CHR = focal_chr, BP = focal_bp,
               n_cond_snps = n_cond,
               n_cond_snps_after_miss_filter = n_after,
               p_marginal = p_marg, p_c = p_c, status = status)
  }

  focal_row <- ma_chr[SNP == focal_snp]
  if (nrow(focal_row) == 0) return(make_row(status = "missing_in_sumstats"))
  p_marg <- focal_row$p[1]

  cond_snps <- selected_chr[SNP != focal_snp & abs(BP - focal_bp) <= window_bp,
                            SNP]
  if (length(cond_snps) == 0) {
    return(make_row(n_cond = 0L, n_after = 0L,
                    p_marg = p_marg, p_c = p_marg,
                    status = "no_nearby_index_variant"))
  }

  fm   <- fmiss[.(cond_snps), nomatch = NA]
  kept <- fm[!is.na(F_MISS) & F_MISS <= max_f_miss, SNP]
  if (length(kept) == 0) {
    return(make_row(n_cond = length(cond_snps), n_after = 0L,
                    p_marg = p_marg, p_c = p_marg,
                    status = "no_nearby_index_variant_after_miss_filter"))
  }

  cond_file    <- file.path(inter_dir, sprintf("%s.cond.txt",    focal_snp_safe))
  extract_file <- file.path(inter_dir, sprintf("%s.extract.txt", focal_snp_safe))
  out_prefix   <- file.path(inter_dir, focal_snp_safe)
  snp_log      <- file.path(log_dir,   sprintf("%s.gcta.log",    focal_snp_safe))
  out_file     <- paste0(out_prefix, ".cma.cojo")
  if (file.exists(out_file)) file.remove(out_file)

  writeLines(kept,               cond_file)
  writeLines(c(focal_snp, kept), extract_file)

  status <- system2(
    gcta_bin,
    args = c("--bfile",     ref_prefix,
             "--chr",       focal_chr,
             "--extract",   extract_file,
             "--cojo-file", chr_ma_file,
             "--cojo-cond", cond_file,
             "--out",       out_prefix),
    stdout = snp_log, stderr = snp_log
  )
  if (status != 0) {
    return(make_row(n_cond = length(cond_snps), n_after = length(kept),
                    p_marg = p_marg, status = "cojo_nonzero_exit"))
  }
  if (!file.exists(out_file)) {
    return(make_row(n_cond = length(cond_snps), n_after = length(kept),
                    p_marg = p_marg, status = "cojo_no_output"))
  }

  cojo_res <- tryCatch(fread(out_file), error = function(e) NULL)
  if (is.null(cojo_res) || nrow(cojo_res) == 0) {
    return(make_row(n_cond = length(cond_snps), n_after = length(kept),
                    p_marg = p_marg, status = "cojo_empty_output"))
  }

  snp_col <- names(cojo_res)[toupper(names(cojo_res)) == "SNP"][1]
  p_col   <- names(cojo_res)[toupper(names(cojo_res)) == "PC"][1]
  if (is.na(snp_col) || is.na(p_col)) {
    return(make_row(n_cond = length(cond_snps), n_after = length(kept),
                    p_marg = p_marg, status = "unexpected_cojo_output"))
  }

  focal_out <- cojo_res[get(snp_col) == focal_snp]
  if (nrow(focal_out) == 0) {
    return(make_row(n_cond = length(cond_snps), n_after = length(kept),
                    p_marg = p_marg, status = "focal_missing_in_output"))
  }

  make_row(n_cond  = length(cond_snps),
           n_after = length(kept),
           p_marg  = p_marg,
           p_c     = as.numeric(focal_out[[p_col]][1]),
           status  = "ok")
}

# -----------------------------------------------------------------------------
# 11. Run conditional analysis in parallel
# -----------------------------------------------------------------------------
log_msg("Starting conditional analysis on ", nrow(selected_ref),
        " focal variants using ", opt$threads, " worker(s)...")

work_list <- lapply(seq_len(nrow(selected_ref)), function(i) {
  list(focal_snp      = selected_ref$SNP[i],
       focal_snp_safe = selected_ref$SNP_safe[i],
       focal_chr      = selected_ref$CHR[i],
       focal_bp       = selected_ref$BP[i])
})

run_one <- function(w) {
  ch_key <- as.character(w$focal_chr)
  run_cojo_cond(
    focal_snp      = w$focal_snp,
    focal_snp_safe = w$focal_snp_safe,
    focal_chr      = w$focal_chr,
    focal_bp       = w$focal_bp,
    selected_chr   = selected_by_chr[[ch_key]],
    ma_chr         = ma[.(w$focal_chr)],
    chr_ma_file    = chr_ma_paths[[ch_key]],
    fmiss          = fmiss,
    gcta_bin       = opt$gcta,
    ref_prefix     = opt$ref,
    inter_dir      = inter_dir,
    log_dir        = log_dir,
    window_bp      = opt$window,
    max_f_miss     = opt$maxmiss
  )
}

t0 <- Sys.time()
if (opt$threads > 1L && .Platform$OS.type == "unix") {
  results <- mclapply(work_list, run_one,
                      mc.cores       = opt$threads,
                      mc.preschedule = FALSE)
} else {
  if (opt$threads > 1L) {
    log_msg("Note: mclapply unavailable on Windows; running serially.")
  }
  results <- lapply(work_list, run_one)
}
log_msg("Wall time for COJO loop: ",
        format(round(difftime(Sys.time(), t0, units = "secs"), 1)))

err_idx <- which(vapply(results, inherits, logical(1), "try-error"))
if (length(err_idx) > 0) {
  log_msg("WARNING: ", length(err_idx),
          " worker(s) returned an error; placeholder rows written.")
  for (i in err_idx) {
    results[[i]] <- data.table(
      SNP = work_list[[i]]$focal_snp,
      CHR = work_list[[i]]$focal_chr,
      BP  = work_list[[i]]$focal_bp,
      n_cond_snps = NA_integer_,
      n_cond_snps_after_miss_filter = NA_integer_,
      p_marginal = NA_real_, p_c = NA_real_,
      status = "worker_error"
    )
  }
}

cond_res <- rbindlist(results, fill = TRUE)
log_msg("Conditional analysis complete: ", nrow(cond_res), " variants processed")

# -----------------------------------------------------------------------------
# 12. Threshold, status breakdown, outputs (atomic writes -- review item 6)
# -----------------------------------------------------------------------------
cond_res[, p_c := as.numeric(p_c)]
cond_res[, cond_independent := !is.na(p_c) & p_c < opt$pthresh]

status_tbl <- as.data.table(table(cond_res$status, useNA = "ifany"))
setnames(status_tbl, c("status", "n"))
log_msg("Status breakdown:")
log_block("status_breakdown",
          paste(capture.output(print(status_tbl)), collapse = "\n"))
print(status_tbl)
write_atomic(status_tbl, file.path(opt$workdir, "status_breakdown.tsv"))

log_msg("Conditionally independent: ",
        sum(cond_res$cond_independent, na.rm = TRUE),
        " / ", nrow(cond_res))

out_all  <- file.path(opt$workdir, "conditional_independence_all.tsv")
out_keep <- file.path(opt$workdir, "conditional_independence_retained.tsv")
out_excl <- file.path(opt$workdir, "selected_excluded_from_cond.tsv")

write_atomic(cond_res,                           out_all)
write_atomic(cond_res[cond_independent == TRUE], out_keep)

excluded <- rbindlist(
  Filter(Negate(is.null), exclusion_log),
  fill = TRUE
)
if (nrow(excluded) == 0) {
  excluded <- data.table(SNP = character(), CHR = integer(),
                         BP = integer(), reason = character())
}
unaccounted <- selected[!SNP %in% cond_res$SNP & !SNP %in% excluded$SNP,
                        .(SNP, CHR, BP, reason = "other_pre_loop_exclusion")]
excluded <- rbind(excluded, unaccounted, fill = TRUE)
write_atomic(excluded, out_excl)

reason_summary <- if (nrow(excluded) > 0) {
  paste(sprintf("%s=%d",
                names(table(excluded$reason)),
                as.integer(table(excluded$reason))),
        collapse = ", ")
} else "none"

log_msg("Wrote: ", out_all)
log_msg("Wrote: ", out_keep)
log_msg("Wrote: ", out_excl, " (", nrow(excluded), " variants; reasons: ",
        reason_summary, ")")
log_msg("Done.")
