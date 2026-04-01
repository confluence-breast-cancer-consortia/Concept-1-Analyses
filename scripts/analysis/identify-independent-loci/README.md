# identify-independent-loci

Greedy forward selection of independent GWAS loci based on distance, R², and D' criteria.

Given a set of significant variants from a GWAS meta-analysis and a pre-computed LD matrix, this tool selects a set of independent index variants by iterating through candidates (sorted by P-value) and excluding any variant that is within a distance threshold or in LD (by R² or D') with an already-selected variant.

## Repository structure

```
├── identify_independent_loci.R   # Core R script (shared by both platforms)
├── hpc/
│   └── run_local_biowulf.sh      # SLURM wrapper for Biowulf / HPC
├── dnanexus/
│   ├── dxapp.json                 # Applet specification
│   ├── src/
│   │   └── run_identify_loci.sh   # Applet shell wrapper
│   ├── build.sh                   # Build helper (stages R script + builds applet)
│   └── launch_identify_loci.sh    # Local orchestration script for dx run
└── README.md
```

## Prerequisites

- **R** (≥ 3.6) with `data.table`
- **PLINK 1.9** (for LD computation only; not needed if using a pre-computed LD file)

## Inputs

| File | Description |
|------|-------------|
| `sigres.txt` | Tab-delimited meta-analysis results with columns: `MarkerName`, `Chromosome`, `Position`, `P-value`, `metaltype` |
| `merged_ref.bim` | Reference panel .bim file (for SNP overlap check) |
| `*.ld` | Pre-computed pairwise LD file from `plink --r2 dprime` |

## Parameters

| Parameter | Default | Description |
|-----------|---------|-------------|
| `--metaltype` | `Pooled` | Value to filter the `metaltype` column |
| `--dist_kb` | `500` | Distance cutoff in kb |
| `--r2_max` | `0.1` | R² threshold — variant pairs above this are considered in LD |
| `--dp_max` | `0.3` | D' threshold — variant pairs above this are considered in LD |
| `--outprefix` | `result` | Prefix for output file |

## Output

A tab-delimited file `{outprefix}_{metaltype}.index_variants.tsv` with columns:

| Column | Description |
|--------|-------------|
| `SNP` | Variant identifier |
| `CHR` | Chromosome |
| `BP` | Base pair position |
| `P` | P-value |
| `in_ref` | Whether the variant is in the reference panel |
| `LOCUS_ID` | Sequential index of selected locus |
| `useLD` | Whether LD information was used to evaluate this variant |

---

## Running on HPC (Biowulf / SLURM)

### Step 1: Compute LD (once per reference panel)

```bash
sinteractive --cpus-per-task=8 --mem=32g --gres=lscratch:50

module load plink/1.9
plink \
  --bfile /path/to/merged_ref \
  --r2 dprime \
  --ld-window-kb 5000 \
  --ld-window 999999 \
  --ld-window-r2 0.01 \
  --out /path/to/output/merged_ref.ld_pairs_5mb \
  --memory 25000 \
  --threads 8
```

### Step 2: Run greedy selection

```bash
bash hpc/run_local_biowulf.sh \
  --sigres   /path/to/Mar20sigres.txt \
  --bfile    /path/to/merged_ref \
  --ld-file  /path/to/merged_ref.ld_pairs_5mb.ld \
  --outdir   /path/to/results \
  --outprefix Mar20 \
  --metaltype Pooled
```

Or via SLURM batch:

```bash
sbatch --cpus-per-task=2 --mem=16g --time=1:00:00 \
  hpc/run_local_biowulf.sh \
  --sigres   /path/to/Mar20sigres.txt \
  --bfile    /path/to/merged_ref \
  --ld-file  /path/to/merged_ref.ld_pairs_5mb.ld \
  --outdir   /path/to/results \
  --outprefix Mar20 \
  --metaltype Pooled
```

### Batch across multiple ancestries

```bash
for mt in Pooled EAS EUR_BCAC EUR_GSA AFR AMR SAS; do
  sbatch --cpus-per-task=2 --mem=16g --time=0:30:00 \
    --job-name="loci_${mt}" \
    hpc/run_local_biowulf.sh \
    --sigres   /path/to/Mar20sigres.txt \
    --bfile    /path/to/merged_ref \
    --ld-file  /path/to/merged_ref.ld_pairs_5mb.ld \
    --outdir   /path/to/results \
    --outprefix Mar20 \
    --metaltype "$mt" \
    --skip-ld
done
```

---

## Running on DNAnexus

### One-time setup

1. Upload reference files:

```bash
dx mkdir -p /ref/
dx upload merged_ref.bim Mar20.ld_pairs_5mb.ld Mar20sigres.txt --destination /ref/
```

2. Build the applet:

```bash
cd dnanexus/
bash build.sh
```

3. (Optional) Move applet to a folder:

```bash
dx mv identify_independent_loci /applets/
```

### Run the applet

```bash
dx run /applets/identify_independent_loci \
  -isigres_file=/ref/Mar20sigres.txt \
  -iref_bim=/ref/merged_ref.bim \
  -ild_file=/ref/Mar20.ld_pairs_5mb.ld \
  -imetaltype=Pooled \
  -ioutprefix=Mar20 \
  --instance-type mem2_ssd1_v2_x4 \
  --priority high \
  --destination /results/ \
  -y
```

### Using the launch script (with LD caching)

The launch script automatically checks for a cached LD file on DNAnexus and only runs Swiss Army Knife + plink if none exists:

```bash
bash dnanexus/launch_identify_loci.sh \
  --project project-XXXX \
  --sigres  /results/Mar20sigres.txt \
  --ref-prefix /ref/merged_ref \
  --outprefix Mar20 \
  --metaltype Pooled
```

### Computing LD on DNAnexus (if not pre-computed)

```bash
dx run swiss-army-knife \
  -iin="/ref/merged_ref.bed" \
  -iin="/ref/merged_ref.bim" \
  -iin="/ref/merged_ref.fam" \
  -icmd="plink --bfile merged_ref \
         --r2 dprime \
         --ld-window-kb 5000 \
         --ld-window 999999 \
         --ld-window-r2 0.01 \
         --out merged_ref.ld_pairs_5mb \
         --memory \$(awk '/MemTotal/{printf \"%d\", \$2/1024*0.8}' /proc/meminfo) \
         --threads \$(nproc)" \
  --instance-type mem2_ssd1_v2_x8 \
  --destination /ref/ \
  -y
```

---

## Algorithm

1. Load significant variants and filter by `metaltype`
2. Sort candidates: reference-panel variants first, then by P-value (ascending)
3. For each candidate (in order):
   - **Distance check**: skip if within `dist_kb` of any already-selected variant on the same chromosome
   - **LD check**: skip if in LD (R² ≥ `r2_max` or D' ≥ `dp_max`) with any already-selected variant
   - Otherwise, select as an independent index variant

The algorithm is deterministic — identical inputs always produce identical output.

## Memory considerations

The LD file can be large (the default `merged_ref.ld_pairs_5mb.ld` is ~4.9 GB). The R script reads only the 4 required columns (`SNP_A`, `SNP_B`, `R2`, `DP`) to reduce peak memory. Recommended minimum: 16 GB RAM for HPC, `mem2_ssd1_v2_x4` instance on DNAnexus.
