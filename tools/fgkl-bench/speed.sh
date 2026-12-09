#!/usr/bin/env bash
# THROWAWAY: every kernel, interleaved, ROUNDS rounds (the first is discarded when reporting).
#   speed.sh TOOL PORT DATA OUT ROUNDS
# TOOL is HaplotypeCaller or Mutect2; the window is chr20:10,000,001-14,000,000 of validation-data-v1.
set -euo pipefail
TOOL=$1; PORT=$2; DATA=$3; OUT=$4; ROUNDS=${5:-6}
HERE=$(cd "$(dirname "$0")" && pwd)
REGION=${REGION:-chr20:10000001-14000000}
BAM=${BAM:-$DATA/NA12878.bam}
mkdir -p "$OUT"
if command -v gtime >/dev/null; then TIME="gtime -v"; elif [ "$(uname)" = Darwin ]; then TIME="/usr/bin/time -l"; else TIME="/usr/bin/time -v"; fi
for round in $(seq 1 "$ROUNDS"); do
  for k in $("$HERE/kernels.sh" list); do
    d=$OUT/$k; mkdir -p "$d"
    vcf=$d/r$round.vcf.gz
    # shellcheck disable=SC2046
    env $("$HERE/kernels.sh" env "$k") $TIME "$PORT" "$TOOL" -R "$DATA/chr20.fasta" -I "$BAM" -L "$REGION" \
      -O "$vcf" --add-output-vcf-command-line false $("$HERE/kernels.sh" args "$k") ${EXTRA_ARGS:-} \
      >"$d/r$round.out" 2>"$d/r$round.err" || { echo "FAILED $k round $round"; tail -20 "$d/r$round.err"; }
    sha=$( (gzip -dc "$vcf" 2>/dev/null | grep -v '^##' | shasum -a 256 | cut -c1-16) || echo none)
    echo "$TOOL $k round=$round body_sha=$sha $(grep -h PAIRHMM_TIMING "$d/r$round.err" | head -1)" | tee -a "$OUT/summary.txt"
  done
done
