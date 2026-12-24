#!/bin/sh
# Check that everything Pan_TE calls is present and runs.
# Runs at the end of the Docker build, and on any built image:
#   singularity exec pan_te.sif sh /opt/Pan_TE/containers/smoke_test.sh

fail=0

check() {  # name, command...
  name=$1; shift
  if out=$("$@" 2>&1); then
    printf '  ok    %-22s %s\n' "$name" "$(printf '%s\n' "$out" | grep -m1 -iE '[0-9]+\.[0-9]+' | cut -c1-60)"
  else
    printf '  FAIL  %-22s (%s)\n' "$name" "$*"
    printf '%s\n' "$out" | tail -3 | sed 's/^/          /'
    fail=1
  fi
}

on_path() { command -v "$1" > /dev/null && echo "$(command -v "$1")"; }

echo "== Pan_TE container tools =="

# Custom tools built from source
check dtr               dtr --version
check look4ltrs         on_path look4ltrs
check mdl-repeat        on_path mdl-repeat
check FastGA            on_path FastGA
check GIXmake           on_path GIXmake
check build_ltr_library test -s "$PAN_TE_LTR_LIBRARY_BUILDER"

# Core tools (bin/preflight.py CORE_TOOLS)
for t in samtools bedtools dustmasker trf rmblastn blastn makeblastdb mafft abpoa \
         RepeatMasker hmmbuild nhmmer spoa cd-hit-est; do
  check "$t" on_path "$t"
done

# Optional tools and classification
for t in sourmash iqtree TEsorter barrnap RepeatClassifier java javac; do
  check "$t" on_path "$t"
done
check java-runs         sh -c 'java -version 2>&1 | head -1'
check javac-runs        sh -c 'javac -version 2>&1 | head -1'

# Perl and Python modules (bin/preflight.py PERL_MODULES / PYTHON_MODULES)
check perl-Log4perl     perl -MLog::Log4perl -e 'print "Log::Log4perl $Log::Log4perl::VERSION\n"'
check perl-ForkManager  perl -MParallel::ForkManager -e 'print "Parallel::ForkManager $Parallel::ForkManager::VERSION\n"'
check python-modules    python3 -c 'import Bio, numpy, scipy, psutil; print("biopython", Bio.__version__, "numpy", numpy.__version__)'

# ClassifyTE env + template
check ClassifyTE_env    "$CLASSIFYTE_ENV_PREFIX/bin/python" -c 'import sklearn, numpy, pandas, networkx; print("scikit-learn", sklearn.__version__)'
check ClassifyTE-models sh -c 'n=$(ls /opt/ClassifyTE/models/*.pkl | wc -l); [ "$n" -gt 0 ] && echo "$n models"'
check ClassifyTE-code   sh -c 'for f in evaluate.py generate_feature_file_parallel.py nodes/tree.txt nodes/node.txt features/KmersFeaturesCollector.java; do test -s "/opt/ClassifyTE/$f" || { echo "missing /opt/ClassifyTE/$f"; exit 1; }; done; echo "code + nodes present"'

# Pipeline entry points
check Pan_TE-help       sh -c 'Pan_TE --help 2>&1 | grep -m1 -E "Usage|Pan_TE"'

# Full preflight on a small random genome, with a writable ClassifyTE copy
T=$(mktemp -d)
awk 'BEGIN { srand(1); print ">chr1"; for (i = 0; i < 20000; i++) { printf "%s", substr("ACGT", int(rand() * 4) + 1, 1); if (i % 60 == 59) print "" } print "" }' > "$T/genome.fa"
pan_te-classifyte-dir "$T/ClassifyTE" > /dev/null
# No pipe here: a pipe would report tail's exit status and hide a failed preflight.
check Pan_TE-check-env  sh -c "cd '$T' && Pan_TE --genome genome.fa --out-dir run --model-dir '$T/ClassifyTE' --threads 2 --check-env"

# ClassifyTE k-mer step under parallel load: 30 sequences, 8 jobs, every output non-empty.
# (kanalyze used to share segment files between jobs and silently produce empty or
# wrong k-mer counts.)
K=$T/ClassifyTE/features/kanalyze-2.0.0
mkdir -p "$K/input_data"
for i in $(seq 1 30); do
  awk -v s="$i" 'BEGIN { srand(s); print ">s" s; for (j = 0; j < 1500; j++) printf "%s", substr("ACGT", int(rand() * 4) + 1, 1); print "" }' > "$K/input_data/seq$i.fasta"
done
ls "$K/input_data" > "$K/code/list.txt"
kmer_check() {  # kanalyze dir: run 8 parallel jobs, require all 90 outputs non-empty
  (cd "$1/code" && OMP_NUM_THREADS=8 KANALYZE_JOBS=8 ./runKanalyzer_parallel > /dev/null) || return 1
  n=0
  for f in "$1"/output_data/2mer/*.txt "$1"/output_data/3mer/*.txt "$1"/output_data/4mer/*.txt; do
    [ -s "$f" ] && n=$((n + 1))
  done
  echo "$n/90 k-mer outputs non-empty"
  [ "$n" -eq 90 ]
}
check kanalyze-parallel kmer_check "$K"
rm -rf "$T"

if [ "$fail" -ne 0 ]; then
  echo "== smoke test FAILED =="
  exit 1
fi
echo "== all tools present =="
