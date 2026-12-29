# Pan_TE container

One image with everything Pan_TE runs: the `pan_te` conda environment from
`environment.yml`, the four tools Pan_TE builds from source (look4ltrs, FastGA,
mdl-repeat, te-looker `dtr`), the isolated `ClassifyTE_env`, and ClassifyTE with its
trained models. Nothing is downloaded at run time, so the `.sif` works on an offline
cluster.

## Pinned versions

| Component | Version | Source |
|---|---|---|
| Pan_TE | the commit you build from | this repository |
| Look4LTRs | commit recorded in `submodule/Look4LTRs` | + `patches/look4ltrs-static-linking.patch` |
| FastGA | commit recorded in `submodule/FastGA` | |
| mdl-repeat | v1.0.1 | recipe version |
| te-looker | v0.3.0 + `patches/te-looker-0.3.1-memory-and-version.patch` → 0.3.1 | one k-mer buffer: ~56 GB instead of ~110 GB peak for a 3.1 Gb genome |
| conda packages | resolved at build time | exact list saved as `*.lock.txt` next to the `.sif` |

## Build (on a machine with internet access)

```sh
sh containers/build.sh            # -> containers/singularity/pan_te_1.2.0.sif
```

This builds the Docker image, converts it to a `.sif`, runs `containers/smoke_test.sh`
inside it (every tool, Perl/Python module, the ClassifyTE env and a full
`Pan_TE --check-env`), and writes the conda lock files and a sha256.

The ClassifyTE models are fetched from Google Drive with `gdown` during the build. If that
download is blocked, download `ClassifyTE_Models.zip` manually, put it in `containers/`
and build again.

## ClassifyTE needs a writable copy

ClassifyTE writes its k-mer files and compiles Java classes inside its own directory, so
the copy in the image (`/opt/ClassifyTE`) can't be used as `--model-dir` directly. Make a
writable copy first, one per concurrent run:

```sh
singularity exec pan_te_1.2.0.sif pan_te-classifyte-dir /path/to/ClassifyTE_run1
```

ClassifyTE's k-mer step (`features/kanalyze-2.0.0/code/runKanalyzer_parallel`) runs at most
32 kanalyze jobs at once; set `KANALYZE_MAX_JOBS` to change that. It stops with an error
listing any sequence whose k-mer counts are missing, instead of letting the classifier run
on incomplete features.

## Run

Bind every filesystem that holds your input, output and the ClassifyTE copy (`--bind`):

```sh
singularity exec --bind /data pan_te_1.2.0.sif pan_te-classifyte-dir /data/ClassifyTE_run1
singularity exec --bind /data pan_te_1.2.0.sif \
  Pan_TE --genome /data/genome.fa --threads 32 --model-dir /data/ClassifyTE_run1 --out-dir /data/run1
```

### SLURM example

Replace the `<...>` values with your site's account, partition, image path and the
filesystems to bind.

```sh
#!/bin/sh
#SBATCH -A <account>
#SBATCH -p <partition>
#SBATCH -J pan_te
#SBATCH -c 64
#SBATCH --mem=600G
#SBATCH -t 2-00:00:00
#SBATCH -o logs/%x_%j.out

set -eu
SIF=<path/to>/pan_te_1.2.0.sif
BIND=<filesystems holding the data, e.g. /data,/scratch>
GENOME=<path/to>/genome.fa
OUT=<path/to>/results/$(basename "$GENOME" .fa)

# Temporary files on node-local disk. On some clusters /tmp is RAM-backed (tmpfs) and
# counts against the job's memory; point TMPDIR at local scratch there.
SCR=${SLURM_TMPDIR:-${TMPDIR:-/tmp}}/pan_te_$SLURM_JOB_ID
mkdir -p "$SCR"
export TMPDIR=$SCR SINGULARITYENV_TMPDIR=$SCR APPTAINERENV_TMPDIR=$SCR

run() { singularity exec --bind "$BIND" "$SIF" "$@"; }
run pan_te-classifyte-dir "$SCR/ClassifyTE"           # writable copy, one per job
run Pan_TE --genome "$GENOME" --threads "$SLURM_CPUS_PER_TASK" \
  --model-dir "$SCR/ClassifyTE" --out-dir "$OUT"
```

Pan_TE reads the job's memory limit from `SLURM_MEM_PER_NODE` (passed into the container)
and stops before te-looker if it is too small. The output directory holds Pan_TE's
checkpoints, so resubmitting the same job resumes it; only the unfinished steps run again.

### Resources measured on a human genome

T2T-CHM13 v2.0 (3.1 Gb), `--genome` mode, defaults, one node with 190 cores (AMD EPYC):

| Step | Wall time |
|---|---|
| genome processing | 2 min |
| LTR detection (runs alongside mdl-repeat) | 50 min |
| mdl-repeat | 2 h 55 min |
| te-looker | 56 min |
| combine + classification | 18 min |
| **total** | **~4 h 25 min** |

Peak memory was ~485 GB (te-looker alone ~57 GB). CPU efficiency over the run was ~9%,
so several genomes per node with fewer threads each use a large node better than one
genome with all cores.
