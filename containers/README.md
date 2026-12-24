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

## Build (online machine, e.g. the HP Z640)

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

```sh
singularity exec --bind /ngc,/scratch pan_te_1.2.0.sif \
  Pan_TE --genome genome.fa --threads 32 --model-dir /path/to/ClassifyTE_run1 --out-dir run1
```

### NGC SLURM nodes (`compute` partition)

```sh
#!/bin/sh
#SBATCH -A gm_kb
#SBATCH -p compute
#SBATCH -J pan_te
#SBATCH -c 64
#SBATCH --mem=200G                # te-looker alone needs ~56 GB for a 3.1 Gb genome
#SBATCH --gres=scratch:500        # local scratch, GB
#SBATCH -t 5-00:00:00
#SBATCH -o logs/%x_%j.out

set -eu
SIF=/ngc/projects/gm/data/research_projects/HERV-GRAPH/tools/Pan_TE/pan_te_1.2.0.sif
GENOME=/path/to/genome.fa
OUT=/path/to/results/$(basename "$GENOME" .fa)

# /tmp is RAM on these nodes: keep temporary files on local scratch
export TMPDIR=/scratch/$SLURM_JOB_ID
export SINGULARITYENV_TMPDIR=$TMPDIR APPTAINERENV_TMPDIR=$TMPDIR

singularity exec --bind /ngc,/scratch "$SIF" pan_te-classifyte-dir "$TMPDIR/ClassifyTE"
singularity exec --bind /ngc,/scratch "$SIF" \
  Pan_TE --genome "$GENOME" --threads "$SLURM_CPUS_PER_TASK" \
    --model-dir "$TMPDIR/ClassifyTE" --out-dir "$OUT"
```

Pan_TE reads the job's memory limit from `SLURM_MEM_PER_NODE` (passed into the container)
and stops before te-looker if it is too small. The output directory holds Pan_TE's
checkpoints, so resubmitting the same job resumes it.
