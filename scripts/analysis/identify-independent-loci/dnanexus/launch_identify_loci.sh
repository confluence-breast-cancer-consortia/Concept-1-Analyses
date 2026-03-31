#!/bin/bash
# launch_identify_loci.sh
#
# Local orchestration script for the independent loci identification workflow.
# Run this from your laptop or Biowulf — it submits jobs to DNAnexus.
#
# Usage:
#   # First run (computes LD, then runs selection):
#   bash launch_identify_loci.sh \
#     --project project-XXXX \
#     --sigres  /results/Mar20sigres.txt \
#     --ref-prefix /ref/merged_ref \
#     --outprefix Mar20 \
#     --metaltype Pooled
#
#   # Subsequent runs (reuses cached LD, just reruns selection with new params):
#   bash launch_identify_loci.sh \
#     --project project-XXXX \
#     --sigres  /results/Mar20sigres.txt \
#     --ref-prefix /ref/merged_ref \
#     --outprefix Mar20 \
#     --metaltype Asian \
#     --r2-max 0.05 \
#     --dp-max 0.5

set -euo pipefail

# ── Defaults ─────────────────────────────────────────────────────────────────
PROJECT=""
SIGRES=""
REF_PREFIX=""             # e.g. /ref/merged_ref → expects .bed .bim .fam
OUTPREFIX="result"
METALTYPE="Pooled"
DIST_KB=500
R2_MAX=0.1
DP_MAX=0.3
LD_CACHE_DIR="/ld_cache"  # project folder where LD files are cached
LD_FILE=""                # override: explicit LD file-id or path
SAK_INSTANCE="mem2_ssd1_v2_x8"
R_INSTANCE="mem1_ssd1_v2_x4"
DEST_DIR="/results"
WAIT=false                # --wait to block until completion

# ── Parse arguments ──────────────────────────────────────────────────────────
while [[ $# -gt 0 ]]; do
  case $1 in
    --project)      PROJECT="$2";      shift 2 ;;
    --sigres)       SIGRES="$2";       shift 2 ;;
    --ref-prefix)   REF_PREFIX="$2";   shift 2 ;;
    --outprefix)    OUTPREFIX="$2";    shift 2 ;;
    --metaltype)    METALTYPE="$2";    shift 2 ;;
    --dist-kb)      DIST_KB="$2";      shift 2 ;;
    --r2-max)       R2_MAX="$2";       shift 2 ;;
    --dp-max)       DP_MAX="$2";       shift 2 ;;
    --ld-file)      LD_FILE="$2";      shift 2 ;;
    --ld-cache-dir) LD_CACHE_DIR="$2"; shift 2 ;;
    --sak-instance) SAK_INSTANCE="$2"; shift 2 ;;
    --r-instance)   R_INSTANCE="$2";   shift 2 ;;
    --dest)         DEST_DIR="$2";     shift 2 ;;
    --wait)         WAIT=true;         shift ;;
    *) echo "Unknown argument: $1"; exit 1 ;;
  esac
done

# ── Validate ─────────────────────────────────────────────────────────────────
if [[ -z "$PROJECT" || -z "$SIGRES" || -z "$REF_PREFIX" ]]; then
  echo "ERROR: --project, --sigres, and --ref-prefix are required."
  exit 1
fi

REF_BASENAME=$(basename "$REF_PREFIX")
LD_EXPECTED_NAME="${REF_BASENAME}.ld_pairs_5mb.ld"

# ── Step 1: Check for cached LD file, compute if missing ────────────────────
if [[ -n "$LD_FILE" ]]; then
  echo "Using user-supplied LD file: $LD_FILE"
  LD_FILE_ID="$LD_FILE"
else
  echo "Checking for cached LD file at ${PROJECT}:${LD_CACHE_DIR}/${LD_EXPECTED_NAME} ..."
  LD_FILE_ID=$(dx find data --name "$LD_EXPECTED_NAME" --path "${PROJECT}:${LD_CACHE_DIR}/" --brief 2>/dev/null | head -1 || true)

  if [[ -n "$LD_FILE_ID" ]]; then
    echo "Found cached LD file: $LD_FILE_ID — skipping plink."
  else
    echo "No cached LD file found. Submitting Swiss Army Knife plink job..."

    # Ensure cache directory exists
    dx mkdir -p "${PROJECT}:${LD_CACHE_DIR}/"

    PLINK_CMD="plink --bfile ${REF_BASENAME} \
      --r2 dprime \
      --ld-window-kb 5000 \
      --ld-window 999999 \
      --ld-window-r2 0.01 \
      --out ${REF_BASENAME}.ld_pairs_5mb \
      --memory \$(awk '/MemTotal/{printf \"%d\", \$2/1024*0.8}' /proc/meminfo) \
      --threads \$(nproc)"

    SAK_JOB=$(dx run swiss-army-knife \
      -iin="${PROJECT}:${REF_PREFIX}.bed" \
      -iin="${PROJECT}:${REF_PREFIX}.bim" \
      -iin="${PROJECT}:${REF_PREFIX}.fam" \
      -icmd="$PLINK_CMD" \
      --instance-type "$SAK_INSTANCE" \
      --destination "${PROJECT}:${LD_CACHE_DIR}/" \
      --brief \
      -y)

    echo "Swiss Army Knife job submitted: $SAK_JOB"
    echo "Waiting for LD computation to finish..."
    dx wait "$SAK_JOB"

    # Find the LD file in the job outputs
    LD_FILE_ID=$(dx find data --name "$LD_EXPECTED_NAME" --path "${PROJECT}:${LD_CACHE_DIR}/" --brief | head -1)
    if [[ -z "$LD_FILE_ID" ]]; then
      echo "ERROR: LD file not found after SAK job completed. Check job logs: dx watch $SAK_JOB"
      exit 1
    fi
    echo "LD computation complete: $LD_FILE_ID"
  fi
fi

# ── Step 2: Run greedy selection applet ──────────────────────────────────────
echo "Submitting greedy selection job..."

WAIT_FLAG=""
if $WAIT; then WAIT_FLAG="--watch"; fi

SELECTION_JOB=$(dx run identify_independent_loci \
  -isigres_file="${PROJECT}:${SIGRES}" \
  -iref_bim="${PROJECT}:${REF_PREFIX}.bim" \
  -ild_file="$LD_FILE_ID" \
  -imetaltype="$METALTYPE" \
  -idist_kb="$DIST_KB" \
  -ir2_max="$R2_MAX" \
  -idp_max="$DP_MAX" \
  -ioutprefix="$OUTPREFIX" \
  --instance-type "$R_INSTANCE" \
  --destination "${PROJECT}:${DEST_DIR}/" \
  --brief \
  -y)

echo "Selection job submitted: $SELECTION_JOB"

if $WAIT; then
  dx watch "$SELECTION_JOB"
fi

echo ""
echo "=== Summary ==="
echo "LD file:       $LD_FILE_ID (cached at ${LD_CACHE_DIR}/)"
echo "Selection job: $SELECTION_JOB"
echo "Parameters:    metaltype=$METALTYPE dist_kb=$DIST_KB r2_max=$R2_MAX dp_max=$DP_MAX"
echo ""
echo "To rerun with different thresholds, use --ld-file $LD_FILE_ID to skip LD step."
