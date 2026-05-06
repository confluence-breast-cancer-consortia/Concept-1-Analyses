#!/bin/bash
# =============================================================================
# DNAnexus applet entry script for conditional_analysis_cojo
#
# Pre-conditions provided by the platform:
#   - Ubuntu 20.04 worker
#   - r-base, r-cran-data.table, r-cran-optparse installed via execDepends
#   - resources/usr/local/bin/{conditional_analysis_overall.R,gcta64,plink}
#     unpacked at /usr/local/bin/ on this worker (already on PATH)
#
# This script:
#   1. Downloads input files into /home/dnanexus/in/<input_name>/
#   2. Reassembles the .bed/.bim/.fam prefix (DNAnexus tracks files
#      individually, but the R script needs a shared prefix).
#   3. Calls the R script.
#   4. Tars per-SNP logs and uploads outputs.
# =============================================================================

set -euo pipefail
set -x

main() {
    # -------------------------------------------------------------------------
    # 0. Sanity check: tooling actually got staged
    # -------------------------------------------------------------------------
    # If any of these are missing, the applet was built without resources/
    # populated correctly (run dnanexus/build.sh, which fetches the binaries).
    for bin in Rscript gcta64 plink; do
        if ! command -v "${bin}" >/dev/null 2>&1; then
            dx-jobutil-report-error \
                "Required tool not found on PATH: ${bin}. \
This usually means dnanexus/resources/usr/local/bin/ was not populated \
before 'dx build'. Run dnanexus/build.sh and rebuild."
        fi
    done

    # -------------------------------------------------------------------------
    # 1. Stage inputs
    # -------------------------------------------------------------------------
    # Files arrive at /home/dnanexus/in/<name>/<original_filename>.
    # dx-download-all-inputs sets <name>_path env vars to the local path.
    dx-download-all-inputs --parallel

    # Reassemble bfile triple under a shared basename. DNAnexus preserves
    # the original filenames, which may differ across .bed/.bim/.fam, so
    # we symlink to a common stem derived from the .bed.
    mkdir -p ./ref
    local ref_basename
    ref_basename="$(basename "${ref_bed_path}" .bed)"
    ln -sf "${ref_bed_path}" "./ref/${ref_basename}.bed"
    ln -sf "${ref_bim_path}" "./ref/${ref_basename}.bim"
    ln -sf "${ref_fam_path}" "./ref/${ref_basename}.fam"
    local ref_prefix="./ref/${ref_basename}"

    mkdir -p ./out

    # -------------------------------------------------------------------------
    # 2. Resolve output prefix
    # -------------------------------------------------------------------------
    if [ -z "${output_prefix:-}" ]; then
        output_prefix="$(basename "${selected_path}" | sed -E 's/\.(tsv|txt|tab)$//')"
    fi

    # -------------------------------------------------------------------------
    # 3. Run the R script
    # -------------------------------------------------------------------------
    # No thread capping needed -- DNAnexus picks the instance based on
    # systemRequirements; --threads cannot exceed nproc on the worker.
    Rscript /usr/local/bin/conditional_analysis_overall.R \
        --selected  "${selected_path}" \
        --sumstats  "${sumstats_path}" \
        --ref       "${ref_prefix}" \
        --workdir   ./out \
        --threads   "${threads}" \
        --window    "${window_bp}" \
        --pthresh   "${p_cond_threshold}" \
        --maxmiss   "${max_f_miss}" \
        --colsnp    "${col_snp}" \
        --cola1     "${col_a1}" \
        --cola2     "${col_a2}" \
        --colfreq   "${col_freq}" \
        --colb      "${col_b}" \
        --colse     "${col_se}" \
        --colp      "${col_p}" \
        --coln      "${col_n}" \
        --colchr    "${col_chr}" \
        --colbp     "${col_bp}"

    # -------------------------------------------------------------------------
    # 4. Stage and upload outputs
    # -------------------------------------------------------------------------
    local stage="./upload"
    mkdir -p "${stage}"

    cp ./out/conditional_independence_all.tsv      \
       "${stage}/${output_prefix}.conditional_independence_all.tsv"
    cp ./out/conditional_independence_retained.tsv \
       "${stage}/${output_prefix}.conditional_independence_retained.tsv"
    cp ./out/selected_excluded_from_cond.tsv       \
       "${stage}/${output_prefix}.selected_excluded_from_cond.tsv"
    cp ./out/status_breakdown.tsv                  \
       "${stage}/${output_prefix}.status_breakdown.tsv"
    cp ./out/conditional.log.txt                   \
       "${stage}/${output_prefix}.conditional.log.txt"

    # Per-SNP logs can be thousands of small files. Tar them so we upload
    # one platform object instead of N. The intermediates/ folder is NOT
    # uploaded -- it's scratch and would create thousands more objects.
    tar -czf "${stage}/${output_prefix}.logs.tar.gz" -C ./out logs

    local results_all
    local results_retained
    local excluded
    local status_breakdown_out
    local run_log
    local logs_archive

    results_all=$(dx upload "${stage}/${output_prefix}.conditional_independence_all.tsv"      --brief)
    results_retained=$(dx upload "${stage}/${output_prefix}.conditional_independence_retained.tsv" --brief)
    excluded=$(dx upload "${stage}/${output_prefix}.selected_excluded_from_cond.tsv"          --brief)
    status_breakdown_out=$(dx upload "${stage}/${output_prefix}.status_breakdown.tsv"         --brief)
    run_log=$(dx upload "${stage}/${output_prefix}.conditional.log.txt"                       --brief)
    logs_archive=$(dx upload "${stage}/${output_prefix}.logs.tar.gz"                          --brief)

    dx-jobutil-add-output results_all          "${results_all}"          --class=file
    dx-jobutil-add-output results_retained     "${results_retained}"     --class=file
    dx-jobutil-add-output excluded             "${excluded}"             --class=file
    dx-jobutil-add-output status_breakdown     "${status_breakdown_out}" --class=file
    dx-jobutil-add-output run_log              "${run_log}"              --class=file
    dx-jobutil-add-output logs_archive         "${logs_archive}"         --class=file
}
