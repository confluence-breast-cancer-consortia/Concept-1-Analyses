#!/usr/bin/env Rscript

# identify_independent_loci.R
# Greedy forward selection of independent GWAS loci based on distance, R², and D'.
#
# The LD file is expected to be pre-computed (e.g. via Swiss Army Knife + plink).
# This script handles only the selection step, which is fast and meant to be
# iterated with different thresholds.
#
# Usage:
#   Rscript identify_independent_loci.R \
#     --sigres   sigres.txt \
#     --bim      merged_ref.bim \
#     --ld_file  merged_ref.ld_pairs_5mb.ld \
#     --outdir   . \
#     --outprefix Mar20 \
#     --metaltype Pooled

suppressPackageStartupMessages({
  library(data.table)
})

# ── CLI arguments (no external dependencies) ─────────────────────────────────
args <- commandArgs(trailingOnly = TRUE)

# Defaults
opts <- list(
  sigres    = NULL,
  bim       = NULL,
  ld_file   = NULL,
  outdir    = ".",
  outprefix = "result",
  metaltype = "Pooled",
  dist_kb   = 500L,
  r2_max    = 0.1,
  dp_max    = 0.3
)

i <- 1L
while (i <= length(args)) {
  key <- sub("^--", "", args[i])
  if (!key %in% names(opts)) stop("Unknown argument: ", args[i])
  if (i + 1L > length(args)) stop("Missing value for: ", args[i])
  val <- args[i + 1L]
  # Coerce to match default type
  if (is.integer(opts[[key]])) {
    opts[[key]] <- as.integer(val)
  } else if (is.numeric(opts[[key]])) {
    opts[[key]] <- as.numeric(val)
  } else {
    opts[[key]] <- val
  }
  i <- i + 2L
}

# ── Validate required args ───────────────────────────────────────────────────
required <- c("sigres", "bim", "ld_file")
missing  <- required[sapply(required, function(x) is.null(opts[[x]]))]
if (length(missing) > 0) stop("Missing required arguments: ", paste0("--", missing, collapse = ", "))

for (f in required) {
  if (!file.exists(opts[[f]])) stop("File not found: ", opts[[f]], " (--", f, ")")
}

dir.create(opts$outdir, showWarnings = FALSE, recursive = TRUE)

# ── Load significant results and filter by metaltype ─────────────────────────
cat("=== identify_independent_loci.R ===\n")
cat("Parameters:\n")
str(opts[!names(opts) %in% "help"])

sigres <- fread(opts$sigres)
if (!"metaltype" %in% names(sigres)) stop("Column 'metaltype' not found in sigres file")
sigres <- sigres[metaltype == opts$metaltype]
if (nrow(sigres) == 0L) stop("No rows remain after filtering metaltype == '", opts$metaltype, "'")
cat("Significant variants after metaltype filter:", nrow(sigres), "\n")

# ── Check overlap with reference panel ───────────────────────────────────────
bim <- fread(opts$bim, select = 2L, col.names = "SNP")

cand <- data.table(
  SNP    = sigres$MarkerName,
  CHR    = sigres$Chromosome,
  BP     = sigres$Position,
  P      = sigres[["P-value"]],
  in_ref = sigres$MarkerName %chin% bim$SNP
)
rm(bim)
cat("Candidates in reference panel:\n")
print(table(cand$in_ref))

# ── Load and filter LD pairs ─────────────────────────────────────────────────
cat("Reading LD file (selecting only needed columns)...\n")
# Plink LD output has ~8 columns; we only need 4. Reading selectively
# cuts peak memory roughly in half (~2.5GB instead of ~5GB for a 4.9GB file).
ld_header <- names(fread(opts$ld_file, nrows = 0L))
ld_header_upper <- toupper(ld_header)
need <- c("SNP_A", "SNP_B", "R2", "DP")
select_idx <- match(need, ld_header_upper)
if (anyNA(select_idx)) stop("LD file missing columns: ", paste(need[is.na(select_idx)], collapse = ", "))
ld <- fread(opts$ld_file, select = select_idx)
setnames(ld, need)

need <- c("SNP_A", "SNP_B", "R2", "DP")
missing_cols <- setdiff(need, names(ld))
if (length(missing_cols) > 0) stop("LD file missing columns: ", paste(missing_cols, collapse = ", "))

# Restrict to candidate SNPs and above thresholds
sig_set <- cand$SNP
ld <- ld[SNP_A %chin% sig_set & SNP_B %chin% sig_set]
ld <- ld[R2 >= opts$r2_max | DP >= opts$dp_max]
cat("LD pairs retained after filtering:", nrow(ld), "\n")

# ── Build hash set for O(1) LD lookups ───────────────────────────────────────
cat("Building LD hash set...\n")
ld_hash <- new.env(hash = TRUE, parent = emptyenv(), size = nrow(ld) * 2L)
for (j in seq_len(nrow(ld))) {
  a <- ld$SNP_A[j]
  b <- ld$SNP_B[j]
  assign(paste0(a, "::", b), TRUE, envir = ld_hash)
  assign(paste0(b, "::", a), TRUE, envir = ld_hash)
}
rm(ld); gc()

# ── Greedy forward selection ─────────────────────────────────────────────────
# Sort: reference-available first (so LD info is usable), then by P-value
setorder(cand, -in_ref, P, CHR, BP)

dist_bp <- as.integer(opts$dist_kb * 1000L)
n_cand  <- nrow(cand)
keep    <- logical(n_cand)

# Per-chromosome trackers
sel_bp_by_chr  <- list()
sel_snp_by_chr <- list()

cat("Running greedy selection on", n_cand, "candidates...\n")
t0 <- proc.time()

for (i in seq_len(n_cand)) {
  if (i %% 5000L == 0L) cat(i, "/", n_cand, "\n")

  snp <- cand$SNP[i]
  chr <- as.character(cand$CHR[i])
  bp  <- cand$BP[i]

  sel_bp  <- sel_bp_by_chr[[chr]]
  sel_snp <- sel_snp_by_chr[[chr]]

  if (length(sel_bp) > 0L) {
    # Distance criterion
    if (any(abs(sel_bp - bp) <= dist_bp)) next

    # LD criterion (hash lookup — O(1) per check)
    skip <- FALSE
    for (s in sel_snp) {
      if (exists(paste0(snp, "::", s), envir = ld_hash, inherits = FALSE)) {
        skip <- TRUE
        break
      }
    }
    if (skip) next
  }

  keep[i] <- TRUE
  sel_bp_by_chr[[chr]]  <- c(sel_bp, bp)
  sel_snp_by_chr[[chr]] <- c(sel_snp, snp)
}

elapsed <- (proc.time() - t0)[["elapsed"]]
cat(sprintf("Greedy selection done in %.1f seconds\n", elapsed))

selected <- cand[keep]
selected[, LOCUS_ID := .I]
selected[, useLD := in_ref]

cat("Selected index variants:", nrow(selected), "\n")
cat("useLD breakdown:\n")
print(table(selected$useLD))

# ── Write output ─────────────────────────────────────────────────────────────
out_file <- file.path(opts$outdir, paste0(opts$outprefix, "_", opts$metaltype, ".index_variants.tsv"))
fwrite(selected, out_file, sep = "\t")
cat("Wrote:", out_file, "\n")
cat("Done.\n")
