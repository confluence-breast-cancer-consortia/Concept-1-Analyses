Conditional Independence Analysis (GCTA-COJO)

Per-SNP conditional independence analysis of GWAS lead variants, runnable
two ways:

1. As a **standalone R script** on Biowulf or any Linux machine with R, GCTA,
   and PLINK 1.9 installed.
2. As a **DNAnexus applet** that wraps the same R script on a DNAnexus
   worker.

Both use the same `conditional_analysis_overall.R` — the applet does not
fork the analysis logic.

## Repository layout

```
.
├── conditional_analysis_overall.R       # The script. Standalone-runnable.
├── README.md
├── .gitignore
└── conditional_analysis_cojo/           # Applet wrapper (dir name == applet name)
    ├── dxapp.json                        #   applet spec (inputs/outputs/deps)
    ├── build.sh                          #   fetches binaries, runs `dx build`
    ├── src/
    │   └── conditional_analysis.sh       #   bash entry script
    └── resources/usr/local/bin/          #   populated by build.sh, gitignored
        ├── conditional_analysis_overall.R
        ├── gcta64
        └── plink
```

`conditional_analysis_cojo/` is the applet directory. DNAnexus convention is
that this directory name match the applet's `name` field in `dxapp.json`,
which is why it isn't called `dnanexus/`.

## Standalone usage

Requires R 4.x, `data.table`, `optparse`, GCTA (≥1.93), PLINK 1.9.

```bash
Rscript conditional_analysis_overall.R \
    --selected  /path/to/index_variants.tsv \
    --sumstats  /path/to/meta.tbl.Neff \
    --ref       /path/to/merged_ref \
    --workdir   ./cojo_out \
    --threads   16
```

On Biowulf:

```bash
module load R GCTA
PLINK=/usr/local/apps/plink/1.9.0-beta4.4/plink \
GCTA=$(which gcta64) \
Rscript conditional_analysis_overall.R \
    --selected ... --sumstats ... --ref ... --workdir ./out --threads 16
```

Full flag list: `--selected --sumstats --ref --workdir --gcta --plink
--window --pthresh --maxmiss --threads --keepscratch --colsnp --cola1
--cola2 --colfreq --colb --colse --colp --coln --colchr --colbp`.
Defaults match METAL output with an Neff column.

### Outputs

In `--workdir`:

- `conditional_independence_all.tsv` — every analyzed SNP, marginal and
  conditional p, status code, conditional-independence flag.
- `conditional_independence_retained.tsv` — subset where `cond_independent
  == TRUE`.
- `selected_excluded_from_cond.tsv` — SNPs that didn't make it into the
  loop, with reason codes.
- `status_breakdown.tsv` — counts by status code for QC.
- `conditional.log.txt` — full run log including sessionInfo, thresholds,
  drop counts, mismatch previews if any.
- `intermediates/` — per-SNP COJO scratch (kept for inspection; safe to
  `rm -rf` after a successful run).
- `logs/` — per-SNP GCTA stdout/stderr.

## DNAnexus applet usage

### Prerequisites

- `dx-toolkit` configured and authenticated (`dx login`)
- A target DNAnexus project where you have CONTRIBUTE access
- The applet supports both `aws:us-east-1` and `aws:eu-central-1`. Add more
  regions to `regionalOptions` in `dxapp.json` if you need them.

### Build environment on Biowulf

**Run the build on an interactive compute node, not a login node.** Biowulf's
login nodes have strict resource limits and a watchdog that kills sessions
exceeding them, which can interrupt a `dx build`. Use `tmux` so an SSH
disconnect doesn't kill the build mid-flight.

```bash
sinteractive --mem=8g --cpus-per-task=2 --time=4:00:00 --gres=lscratch:20
# wait for prompt to switch to cnXXXX

tmux new -s dxbuild
# (if you get disconnected later: ssh back, sinteractive --reuse, tmux attach -t dxbuild)
```

### One-time build

```bash
# Tell dx which project to build into
dx select <project-name-or-id>
dx pwd                        # confirm: project-XXX:/

# Use lscratch for build temp (Biowulf /tmp is mounted noexec)
export TMPDIR=/lscratch/$SLURM_JOB_ID

cd conditional_analysis_cojo
./build.sh
```

`build.sh` fetches the pinned GCTA and PLINK binaries, copies the R script
into `resources/`, and runs `dx build`.

**On the first run** the script will print computed SHA256 sums and warn
that they're not pinned:

```
WARNING: SHA256 not pinned for GCTA.
Computed: <some-hex-value>
Paste that value into .../build.sh as GCTA_SHA256 and rerun.
```

Paste both values back into `build.sh` (the `GCTA_SHA256=""` and
`PLINK_SHA256=""` lines near the top), then run `./build.sh` again.
The second run prints `Verified: ... sha256 OK` and proceeds to `dx build`.

Re-runs are idempotent unless you delete `resources/usr/local/bin/`.

### Running the applet

```bash
dx run conditional_analysis_cojo \
    -iselected=index_variants.tsv \
    -isumstats=meta.tbl.Neff \
    -iref_bed=merged_ref.bed \
    -iref_bim=merged_ref.bim \
    -iref_fam=merged_ref.fam \
    -ithreads=16 \
    --destination /path/in/project/ \
    --watch
```

`--watch` streams the worker log to your terminal — strongly recommended
for first runs.

Six file outputs land in `--destination`:

| Output            | File pattern                                    |
| ----------------- | ----------------------------------------------- |
| results_all       | `*.conditional_independence_all.tsv`            |
| results_retained  | `*.conditional_independence_retained.tsv`       |
| excluded          | `*.selected_excluded_from_cond.tsv`             |
| status_breakdown  | `*.status_breakdown.tsv`                        |
| run_log           | `*.conditional.log.txt`                         |
| logs_archive      | `*.logs.tar.gz`                                 |

The output prefix is derived from the `selected` filename unless
`-ioutput_prefix=...` is given.

### Default instance

`mem1_ssd1_v2_x16` (16 cores, ~32 GB) in both supported regions. Override
per-run with `--instance-type` on `dx run` for larger jobs.

## Versioning

Pinned in `conditional_analysis_cojo/build.sh`:

- GCTA 1.94.1 (statically-linked Linux binary from GitHub Releases)
- PLINK 1.9 build 20231211 (from cog-genomics S3)

Both are downloaded over HTTPS with SHA256 verification. Bump deliberately
in `build.sh` and rerun `./build.sh` to rebuild.

## Iterating

```bash
# Edit the R script
vim conditional_analysis_overall.R

# Test standalone first (much faster feedback than dx build)
Rscript conditional_analysis_overall.R --selected ... # etc.

# Once it works standalone, rebuild the applet
cd conditional_analysis_cojo && ./build.sh

# Test the applet with --watch
dx run conditional_analysis_cojo -i... --watch
```

The standalone R script is the source of truth. If the applet produces
different results than the standalone, the bash wrapper or input staging
is wrong — not the R script.

## Troubleshooting

**Build session drops on Biowulf.** Almost always one of: running on a
login node (use `sinteractive`), or SSH idle timeout (use `tmux`). See the
build environment section above.

**`./build.sh` reports "SHA256 not pinned" but you already pinned a value.**
Make sure you cleared the cached binary first:
`rm -f conditional_analysis_cojo/resources/usr/local/bin/{gcta64,plink}`.
Otherwise `build.sh` skips the download and never gets to the verify step.

**Build downloads succeed but the file isn't a real archive/binary.** The
`verify_or_warn` function in `build.sh` will catch this — it checks file
type before SHA verification — and print the first 500 bytes of what was
downloaded. Usually means an HTTP redirect to an HTML landing page. Update
the URL in `build.sh`.

**`dx build` fails with "Cannot resolve '.'".** Run `dx select <project>`
first. Verify with `dx pwd`.

**`dx build` fails with "destination project is in region X but
regionalOptions do not contain this region".** Add the region to
`regionalOptions` in `dxapp.json`. The instance type
`mem1_ssd1_v2_x16` is available in most regions.

**Applet runtime fails with "command not found: gcta64" or "plink".**
Means `resources/usr/local/bin/` wasn't populated before `dx build`. Run
`./build.sh` from the applet directory and rebuild.

**Applet produces different counts than the standalone.** Check the
`conditional.log.txt` from both runs side by side. Most likely cause is
the input column mapping (`-icol_*` flags) not matching what the standalone
Defaulted to.
