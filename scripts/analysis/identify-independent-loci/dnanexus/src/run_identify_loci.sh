#!/bin/bash
# run_identify_loci.sh
#
# DNAnexus applet wrapper for identify_independent_loci.R
# Expects LD file pre-computed via Swiss Army Knife (see below).
#
# ── Step 1: Compute LD via Swiss Army Knife (run once, reuse) ──────────────
#
#   dx run swiss-army-knife \
#     -iin="project-XXX:/ref/merged_ref.bed" \
#     -iin="project-XXX:/ref/merged_ref.bim" \
#     -iin="project-XXX:/ref/merged_ref.fam" \
#     -icmd="plink --bfile merged_ref \
#            --r2 dprime \
#            --ld-window-kb 5000 \
#            --ld-window 999999 \
#            --ld-window-r2 0.01 \
#            --out merged_ref.ld_pairs_5mb \
#            --memory \$(awk '/MemTotal/{printf \"%d\", \$2/1024*0.8}' /proc/meminfo) \
#            --threads \$(nproc)" \
#     --instance-type mem2_ssd1_v2_x8 \
#     --destination project-XXX:/ld_cache/
#
# ── Step 2: Run this applet for greedy selection (iterate freely) ──────────
#
#   dx run identify_independent_loci \
#     -isigres_file=project-XXX:/results/Mar20sigres.txt \
#     -iref_bim=project-XXX:/ref/merged_ref.bim \
#     -ild_file=project-XXX:/ld_cache/merged_ref.ld_pairs_5mb.ld \
#     -imetaltype=Pooled \
#     -idist_kb=500 \
#     -ir2_max=0.1 \
#     -idp_max=0.3 \
#     -ioutprefix=Mar20

set -euo pipefail

main() {
    echo "=== Staging inputs ==="
    dx-download-all-inputs

    WORKDIR="$HOME/work"
    OUTDIR="$HOME/out/output_files"
    mkdir -p "$WORKDIR" "$OUTDIR"

    # Resolve input file paths (dx-download-all-inputs puts each in ~/in/<name>/)
    SIGRES=$(ls ~/in/sigres_file/*)
    BIM=$(ls ~/in/ref_bim/*)
    LD_FILE=$(ls ~/in/ld_file/*)

    # Collect optional parameters with defaults
    METALTYPE="${metaltype:-Pooled}"
    DIST_KB="${dist_kb:-500}"
    R2_MAX="${r2_max:-0.1}"
    DP_MAX="${dp_max:-0.3}"
    OUTPREFIX="${outprefix:-result}"

    echo "=== Checking R packages ==="
    Rscript -e '
      if (!requireNamespace("data.table", quietly = TRUE))
        install.packages("data.table", repos = "https://cloud.r-project.org")
    '

    echo "=== Running identify_independent_loci.R ==="
    Rscript /home/dnanexus/identify_independent_loci.R \
        --sigres    "$SIGRES" \
        --bim       "$BIM" \
        --ld_file   "$LD_FILE" \
        --outdir    "$WORKDIR" \
        --outprefix "$OUTPREFIX" \
        --metaltype "$METALTYPE" \
        --dist_kb   "$DIST_KB" \
        --r2_max    "$R2_MAX" \
        --dp_max    "$DP_MAX"

    echo "=== Uploading outputs ==="
    cp "$WORKDIR"/*.tsv "$OUTDIR/"
    dx-upload-all-outputs

    echo "=== Done ==="
}

main "$@"
