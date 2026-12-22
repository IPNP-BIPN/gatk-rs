#!/bin/bash
# The `gcnv-ploidy-paths` suite's dump, inside broadinstitute/gatk:4.7.0.0 with tools/python-tools at
# /harness: DetermineGermlineContigPloidy where gcnv-frozen does not reach, for the native port
# (crates/gatk-tools/src/gcnv_ploidy.rs):
#  a) cohort, --mean-bias-standard-deviation 0.5, a convergence window of 20 (the ELBO tracker stops ADVI);
#  c) the same with a deviation of 1;  b) case mode (--model) on a's model, two of the samples;
#  e) c's arguments on a fixture of 24 contigs (wide/, 21 extra autosomes, 20 intervals each);
#  f) case mode on e's model, one of its samples;  d) GATK's defaults throughout, untraced;
#  the edges of make_ploidy_edges.py, untraced: what gcnvkernel refuses and what it takes.
# Prints dump_gcnv.py's lines for the six runs, then one line an edge, `edge<TAB>name<TAB>exit
# status<TAB>digest of its files, or -<TAB>arguments`.
# Usage: ploidy_paths.sh [out]; a run's trace (PLOIDY_TRACE) is under <out>/trace/<run>.
set -e
. /harness/gcnv_frozen_env.sh
. /opt/miniconda/etc/profile.d/conda.sh
conda activate gatk
out=${1:-/tmp/gcnv-ploidy-paths}
mkdir -p $out/fixture $out/log $out/runs $out/edge
python /harness/make_gcnv_fixture.py $out/fixture >&2
mkdir -p $out/wide
python /harness/make_gcnv_fixture.py $out/wide 6 20 21 >&2
cd $out
inputs=""; for i in 0 1 2 3 4 5; do inputs="$inputs -I fixture/sample$i.counts.tsv"; done
common="--max-advi-iter-first-epoch 60 --max-advi-iter-subsequent-epochs 30 --num-thermal-advi-iters 30 \
  --max-training-epochs 4 --min-training-epochs 1 --max-calling-iters 3 \
  --convergence-snr-averaging-window 20 --convergence-snr-countdown-window 5 --convergence-snr-trigger-threshold 0.5"
run() { # name, then args
  name=$1; shift
  mkdir -p $out/trace/$name
  export PYTENSOR_FLAGS="allow_gc=False,base_compiledir=$out/.pytensor${PYTENSOR_EXTRA:+,$PYTENSOR_EXTRA}"
  trace="PYTHONPATH=/harness/ploidy_trace PLOIDY_TRACE=$out/trace/$name"
  [ "$name" = d ] && trace=""
  env $trace \
    gatk --java-options "-Xmx2g -XX:ActiveProcessorCount=2" DetermineGermlineContigPloidy "$@" \
    --output runs/$name > $out/log/$name.txt 2>&1 || { tail -40 $out/log/$name.txt >&2; exit 1; }
}
run a $inputs -L fixture/intervals.interval_list --interval-merging-rule OVERLAPPING_ONLY \
  --contig-ploidy-priors fixture/priors.tsv --output-prefix p --mean-bias-standard-deviation 0.5 $common
run c $inputs -L fixture/intervals.interval_list --interval-merging-rule OVERLAPPING_ONLY \
  --contig-ploidy-priors fixture/priors.tsv --output-prefix p $common
run b -I fixture/sample0.counts.tsv -I fixture/sample3.counts.tsv --model runs/a/p-model --output-prefix q $common
wide=""; for i in 0 1 2 3 4 5; do wide="$wide -I wide/sample$i.counts.tsv"; done
run e $wide -L wide/intervals.interval_list --interval-merging-rule OVERLAPPING_ONLY \
  --contig-ploidy-priors wide/priors.tsv --output-prefix p $common
run f -I wide/sample3.counts.tsv --model runs/e/p-model --output-prefix q $common
run d $inputs -L fixture/intervals.interval_list --interval-merging-rule OVERLAPPING_ONLY \
  --contig-ploidy-priors fixture/priors.tsv --output-prefix p
edge() { # a line of the table
  name=${1%%$'\t'*} args=${1#*$'\t'} rc=0 digest=-
  gatk --java-options "-Xmx2g -XX:ActiveProcessorCount=2" DetermineGermlineContigPloidy \
    ${args//@F@/fixture} --output edge/$name --output-prefix p > log/$name.txt 2>&1 || rc=$?
  if [ $rc = 0 ]; then
    digest=$(cd edge/$name && find * -type f | LC_ALL=C sort | while read -r file; do
      echo "$file $(sha256sum < $file | cut -c1-64)"
    done | sha256sum | cut -c1-64)
  fi
  printf 'edge\t%s\t%s\t%s\t%s\n' "$name" $rc $digest "$args"
}
export -f edge
python /harness/make_ploidy_edges.py fixture runs/a/p-model > edges.in
xargs -d '\n' -P "$(nproc)" -n 1 bash -c 'edge "$0"' < edges.in | LC_ALL=C sort > edges.tsv
python /harness/dump_gcnv.py runs
cat edges.tsv
