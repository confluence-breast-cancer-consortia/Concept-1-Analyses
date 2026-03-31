#!/bin/bash
# run_local_biowulf.sh
#
# Run the independent loci identification pipeline locally on Biowulf.
# Handles plink LD computation (with caching) and R greedy selection.
#
# ── Usage ────────────────────────────────────────────────────────────────────
#
#   # Interactive node (recommended for first run / LD computation):
#   sinteractive --cpus-per-task=8 --mem=32g --gres=lscratch:50
#   bash run_local_biowulf.sh \
#     --sigres   /data/DCEG_Confluence/Kevin/finemap/ref/Mar20sigres.txt \
#     --bfile    /data/DCEG_Confluence/Kevin/finemap/ref/merged_ref \
#     --outdir   /data/DCEG_Confluence/Kevin/finemap/results \
#     --outprefix Mar20 \
#     --metaltype Pooled
#
#   # SLURM batch submission:
#   sbatch --cpus-per-task=8 --mem=32g --gres=lscratch:50 --time=4:00:00 \
#     run_local_biowulf.sh \
#     --sigres   /data/DCEG_Confluence/Kevin/finemap/ref/Mar20sigres.txt \
#     --bfile    /data/DCEG_Confluence/Kevin/finemap/ref/merged_ref \
#     --outdir   /data/DCEG_Confluence/Kevin/finemap/results \
#     --outprefix Mar20 \
#     --metaltype Pooled
#
#   # Rerun selection only (skip plink, use cached LD):
#   bash run_local_biowulf.sh \
#     --sigres   /data/DCEG_Confluence/Kevin/finemap/ref/Mar20sigres.txt \
#     --bfile    /data/DCEG_Confluence/Kevin/finemap/ref/merged_ref \
#     --outdir   /data/DCEG_Confluence/Kevin/finemap/results \
#     --outprefix Mar20 \
#     --metaltype Asian \
#     --r2-max 0.05
#
#   # Batch across multiple metaltypes:
#   for mt in Pooled Asian European African; do
#     sbatch --cpus-per-task=2 --mem=16g --time=0:30:00 \
#       --job-name="loci_${mt}" \
#       run_local_biowulf.sh \
#       --sigres   /data/DCEG_Confluence/Kevin/finemap/ref/Mar20sigres.txt \
#       --bfile    /data/DCEG_Confluence/Kevin/finemap/ref/merged_ref \
#       --outdir   /data/DCEG_Confluence/Kevin/finemap/results \
#       --outprefix Mar20 \
#       --metaltype "$mt" \
#       --skip-ld
#   done
#
# ── SLURM defaults (override via sbatch flags) ──────────────────────────────
#SBATCH --job-name=identify_loci
#SBATCH --output=identify_loci_%j.out
#SBATCH --error=identify_loci_%j.err
#SBATCH --cpus-per-task=8
#SBATCH --mem=32g
#SBATCH --gres=lscratch:50
#SBATCH --time=4:00:00

set -euo pipefail

# ── Defaults ─────────────────────────────────────────────────────────────────
SIGRES=""
BFILE=""
OUTDIR="."
OUTPREFIX="result"
METALTYPE="Pooled"
DIST_KB=500
R2_MAX=0.1
DP_MAX=0.3
LD_FILE=""         # explicit override
SKIP_LD=false      # --skip-ld: expect LD file to already exist in OUTDIR
LD_R2_FLOOR=0.01   # plink --ld-window-r2 (lower bound for LD file generation)
RSCRIPT=""         # path to identify_independent_loci.R (auto-detected below)
USE_LSCRATCH=false # --use-lscratch: run plink in /lscratch for I/O speed

# ── Parse arguments ──────────────────────────────────────────────────────────
while [[ $# -gt 0 ]]; do
  case $1 in
    --sigres)        SIGRES="$2";       shift 2 ;;
    --bfile)         BFILE="$2";        shift 2 ;;
    --outdir)        OUTDIR="$2";       shift 2 ;;
    --outprefix)     OUTPREFIX="$2";    shift 2 ;;
    --metaltype)     METALTYPE="$2";    shift 2 ;;
    --dist-kb)       DIST_KB="$2";      shift 2 ;;
    --r2-max)        R2_MAX="$2";       shift 2 ;;
    --dp-max)        DP_MAX="$2";       shift 2 ;;
    --ld-file)       LD_FILE="$2";      shift 2 ;;
    --skip-ld)       SKIP_LD=true;      shift ;;
    --rscript)       RSCRIPT="$2";      shift 2 ;;
    --use-lscratch)  USE_LSCRATCH=true; shift ;;
    *) echo "Unknown argument: $1"; exit 1 ;;
  esac
done

# ── Validate ─────────────────────────────────────────────────────────────────
if [[ -z "$SIGRES" || -z "$BFILE" ]]; then
  echo "ERROR: --sigres and --bfile are required."
  echo "Run with -h or see header comments for usage."
  exit 1
fi

for f in "$SIGRES" "${BFILE}.bed" "${BFILE}.bim" "${BFILE}.fam"; do
  if [[ ! -f "$f" ]]; then
    echo "ERROR: File not found: $f"
    exit 1
  fi
done

# Auto-detect R script location.
# The R script lives at the repo root (one level up from hpc/).
# Under SLURM, BASH_SOURCE points to the spool copy (/var/spool/slurm/...),
# and SLURM_SUBMIT_DIR is where sbatch was called from — neither is necessarily
# where the script lives. Use scontrol to recover the original script path.
if [[ -z "$RSCRIPT" ]]; then
  SCRIPT_DIR=""

  if [[ -n "${SLURM_JOB_ID:-}" ]]; then
    # Extract original script path from SLURM job record
    ORIG_CMD=$(scontrol show job "$SLURM_JOB_ID" 2>/dev/null \
      | grep -oP 'Command=\K\S+' || true)
    if [[ -n "$ORIG_CMD" && -f "$ORIG_CMD" ]]; then
      SCRIPT_DIR="$(cd "$(dirname "$ORIG_CMD")/.." && pwd)"
    fi
  fi

  # Fallback for interactive / non-SLURM runs
  if [[ -z "$SCRIPT_DIR" ]]; then
    SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
  fi

  RSCRIPT="${SCRIPT_DIR}/identify_independent_loci.R"
fi
if [[ ! -f "$RSCRIPT" ]]; then
  echo "ERROR: R script not found: $RSCRIPT"
  echo "Place identify_independent_loci.R next to this script, or use --rscript."
  exit 1
fi

mkdir -p "$OUTDIR"

# ── Load modules ─────────────────────────────────────────────────────────────
echo "=== Loading modules ==="
module load plink/1.9 2>/dev/null || {
  echo "WARNING: 'module load plink/1.9' failed."
  echo "Checking if plink is already on PATH..."
  if ! command -v plink &>/dev/null; then
    echo "ERROR: plink not found. Load the module or install plink."
    exit 1
  fi
}
module load R 2>/dev/null || {
  if ! command -v Rscript &>/dev/null; then
    echo "ERROR: Rscript not found. Load the R module."
    exit 1
  fi
}

echo "plink: $(which plink)"
echo "R:     $(R --version 2>&1 | head -1)"

# ── Resource detection ───────────────────────────────────────────────────────
NCPUS="${SLURM_CPUS_PER_TASK:-$(nproc)}"
MEM_MB=$(awk '/MemTotal/{printf "%d", $2/1024*0.8}' /proc/meminfo)
echo "CPUs: $NCPUS | Memory for plink: ${MEM_MB} MB"

# ── Step 1: LD computation ──────────────────────────────────────────────────
BFILE_BASENAME=$(basename "$BFILE")
LD_EXPECTED="${OUTDIR}/${BFILE_BASENAME}.ld_pairs_5mb.ld"

if [[ -n "$LD_FILE" ]]; then
  # User provided an explicit LD file
  if [[ ! -f "$LD_FILE" ]]; then
    echo "ERROR: Specified --ld-file not found: $LD_FILE"
    exit 1
  fi
  echo "Using user-supplied LD file: $LD_FILE"

elif [[ -f "$LD_EXPECTED" ]]; then
  # Cached LD file found
  LD_FILE="$LD_EXPECTED"
  echo "Found cached LD file: $LD_FILE — skipping plink."

elif $SKIP_LD; then
  echo "ERROR: --skip-ld was set but no LD file found at: $LD_EXPECTED"
  echo "Run without --skip-ld first, or provide --ld-file."
  exit 1

else
  echo "=== Computing pairwise LD with plink ==="

  # Optionally use lscratch for faster I/O on Biowulf
  if $USE_LSCRATCH && [[ -d "/lscratch/${SLURM_JOB_ID}" ]]; then
    PLINK_WORKDIR="/lscratch/${SLURM_JOB_ID}"
    echo "Using lscratch for plink I/O: $PLINK_WORKDIR"
    # Symlink bfile into lscratch to avoid copying large files
    ln -sf "$(realpath "${BFILE}.bed")" "${PLINK_WORKDIR}/${BFILE_BASENAME}.bed"
    ln -sf "$(realpath "${BFILE}.bim")" "${PLINK_WORKDIR}/${BFILE_BASENAME}.bim"
    ln -sf "$(realpath "${BFILE}.fam")" "${PLINK_WORKDIR}/${BFILE_BASENAME}.fam"
    PLINK_BFILE="${PLINK_WORKDIR}/${BFILE_BASENAME}"
    PLINK_OUT="${PLINK_WORKDIR}/${BFILE_BASENAME}.ld_pairs_5mb"
  else
    PLINK_BFILE="$BFILE"
    PLINK_OUT="${OUTDIR}/${BFILE_BASENAME}.ld_pairs_5mb"
  fi

  plink \
    --bfile "$PLINK_BFILE" \
    --r2 dprime \
    --ld-window-kb 5000 \
    --ld-window 999999 \
    --ld-window-r2 "$LD_R2_FLOOR" \
    --out "$PLINK_OUT" \
    --memory "$MEM_MB" \
    --threads "$NCPUS"

  # Copy back from lscratch if needed
  if $USE_LSCRATCH && [[ -d "/lscratch/${SLURM_JOB_ID}" ]]; then
    cp "${PLINK_OUT}.ld" "$LD_EXPECTED"
    cp "${PLINK_OUT}.log" "${OUTDIR}/"
    echo "Copied LD results from lscratch to: $LD_EXPECTED"
  fi

  LD_FILE="$LD_EXPECTED"
  echo "LD computation complete: $LD_FILE"
fi

# ── Step 2: Greedy selection ─────────────────────────────────────────────────
echo "=== Running greedy selection ==="

Rscript "$RSCRIPT" \
  --sigres    "$SIGRES" \
  --bim       "${BFILE}.bim" \
  --ld_file   "$LD_FILE" \
  --outdir    "$OUTDIR" \
  --outprefix "$OUTPREFIX" \
  --metaltype "$METALTYPE" \
  --dist_kb   "$DIST_KB" \
  --r2_max    "$R2_MAX" \
  --dp_max    "$DP_MAX"

echo ""
echo "=== Complete ==="
echo "Output dir:  $OUTDIR"
echo "LD file:     $LD_FILE (cached for reuse)"
echo "Parameters:  metaltype=$METALTYPE dist_kb=$DIST_KB r2_max=$R2_MAX dp_max=$DP_MAX"
ls -lh "${OUTDIR}/${OUTPREFIX}_${METALTYPE}.index_variants.tsv"
