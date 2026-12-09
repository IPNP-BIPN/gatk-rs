#!/bin/bash
# DetermineGermlineContigPloidy where gcnv-frozen does not reach, traced for the native port
# (crates/gatk-tools/src/gcnv_ploidy.rs) and the golden crates/gatk-tools/tests/data/gcnv_ploidy_paths.txt:
#  a) cohort, --mean-bias-standard-deviation 0.5, a convergence window of 20 (the ELBO tracker stops ADVI);
#  c) the same with a deviation of 1;  b) case mode (--model) on a's model, two of the samples;
#  e) c's arguments on a fixture of 24 contigs (wide/, 21 extra autosomes, 20 intervals each);
#  d) GATK's defaults throughout, untraced (the tracker's window of 5000 decides when ADVI stops).
# Inside broadinstitute/gatk:4.7.0.0 with tools/python-tools at /harness and the output at /out;
# each run's trace (PLOIDY_TRACE) is under /out/<run>/trace, its files under /out/<run>/out.
set -e
. /harness/gcnv_frozen_env.sh
. /opt/miniconda/etc/profile.d/conda.sh
conda activate gatk
out=/out
mkdir -p $out/fixture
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
  mkdir -p $out/$name/trace
  export PYTENSOR_FLAGS="allow_gc=False,base_compiledir=$out/.pytensor${PYTENSOR_EXTRA:+,$PYTENSOR_EXTRA}"
  trace="PYTHONPATH=/harness/ploidy_trace PLOIDY_TRACE=$out/$name/trace"
  [ "$name" = d ] && trace=""
  env $trace \
    gatk --java-options "-Xmx2g -XX:ActiveProcessorCount=2" DetermineGermlineContigPloidy "$@" \
    > $out/$name/log.txt 2>&1 || echo "$name failed" >&2
}
run a $inputs -L fixture/intervals.interval_list --interval-merging-rule OVERLAPPING_ONLY \
  --contig-ploidy-priors fixture/priors.tsv --output a/out --output-prefix p --mean-bias-standard-deviation 0.5 $common
run c $inputs -L fixture/intervals.interval_list --interval-merging-rule OVERLAPPING_ONLY \
  --contig-ploidy-priors fixture/priors.tsv --output c/out --output-prefix p $common
run b -I fixture/sample0.counts.tsv -I fixture/sample3.counts.tsv --model a/out/p-model --output b/out --output-prefix q $common
wide=""; for i in 0 1 2 3 4 5; do wide="$wide -I wide/sample$i.counts.tsv"; done
run e $wide -L wide/intervals.interval_list --interval-merging-rule OVERLAPPING_ONLY \
  --contig-ploidy-priors wide/priors.tsv --output e/out --output-prefix p $common
run d $inputs -L fixture/intervals.interval_list --interval-merging-rule OVERLAPPING_ONLY \
  --contig-ploidy-priors fixture/priors.tsv --output d/out --output-prefix p
echo done >&2
