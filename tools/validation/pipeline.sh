#!/usr/bin/env bash
# One side of the x86 validation: HaplotypeCaller -ERC GVCF, GenotypeGVCFs, VQSR (INDEL then SNP)
# and ApplyVQSR, as the Broad's single-sample germline and JointGenotyping WDLs chain them.
#
#   pipeline.sh OUT 'gatk-or-port command' [UPSTREAM]
#
# With UPSTREAM, every step after HaplotypeCaller reads its input from UPSTREAM instead of OUT, so
# each step is measured on the reference's own input (step-level); without it the side runs on its
# own outputs (chained). HaplotypeCaller always reads the BAM. Inputs come from $DATA (see
# fetch-data.sh); extra HaplotypeCaller arguments, such as --pair-hmm-implementation, from $HC_ARGS.
set -euo pipefail
OUT=$1; TOOL=$2; UP=${3:-$1}
: "${DATA:?DATA must name the directory fetch-data.sh filled}"
REGION=${REGION:-chr20:10000001-14000000}
R=$DATA/chr20.fasta
HERE=$(cd "$(dirname "$0")" && pwd)
# Every step runs under rss_guard.py: a process tree past this many GiB is killed (exit 137), so a
# blow-up fails the step instead of swapping the host. A docker-run GATK is bounded by --memory.
MEM_LIMIT_GIB=${MEM_LIMIT_GIB:-12}
mkdir -p "$OUT"
TIMEFORMAT='real %R user %U sys %S'
run() {
  local name=$1; shift
  echo "+ $name: $TOOL $*" >>"$OUT/commands.txt"
  { time python3 "$HERE/rss_guard.py" "$MEM_LIMIT_GIB" $TOOL "$@" >"$OUT/$name.log" 2>&1; } 2>>"$OUT/times.txt" \
    || { tail -30 "$OUT/$name.log"; exit 1; }
  echo "  ($name)" >>"$OUT/times.txt"
}

if [ -z "${3:-}" ]; then
  run HaplotypeCaller HaplotypeCaller -R "$R" -I "$DATA/NA12878.bam" -L "$REGION" -ERC GVCF \
    -O "$OUT/hc.g.vcf.gz" ${HC_ARGS:-}
fi
run GenotypeGVCFs GenotypeGVCFs -R "$R" -V "$UP/hc.g.vcf.gz" -D "$DATA/dbsnp.vcf.gz" -O "$OUT/gg.vcf.gz"
run VariantRecalibrator.INDEL VariantRecalibrator -R "$R" -V "$UP/gg.vcf.gz" -mode INDEL \
  --max-gaussians 4 -an FS -an ReadPosRankSum -an MQRankSum -an QD -an SOR -an DP \
  -tranche 100.0 -tranche 99.95 -tranche 99.9 -tranche 99.5 -tranche 99.0 -tranche 97.0 -tranche 96.0 \
  -tranche 95.0 -tranche 94.0 -tranche 93.5 -tranche 93.0 -tranche 92.0 -tranche 91.0 -tranche 90.0 \
  --resource:mills,known=false,training=true,truth=true,prior=12 "$DATA/mills.vcf.gz" \
  --resource:axiomPoly,known=false,training=true,truth=false,prior=10 "$DATA/axiompoly.vcf.gz" \
  --resource:dbsnp,known=true,training=false,truth=false,prior=2 "$DATA/dbsnp.vcf.gz" \
  -O "$OUT/indel.recal" --tranches-file "$OUT/indel.tranches"
run VariantRecalibrator.SNP VariantRecalibrator -R "$R" -V "$UP/gg.vcf.gz" -mode SNP \
  --max-gaussians 6 -an QD -an MQRankSum -an ReadPosRankSum -an FS -an MQ -an SOR -an DP \
  -tranche 100.0 -tranche 99.95 -tranche 99.9 -tranche 99.8 -tranche 99.6 -tranche 99.5 -tranche 99.4 \
  -tranche 99.3 -tranche 99.0 -tranche 98.0 -tranche 97.0 -tranche 90.0 \
  --resource:hapmap,known=false,training=true,truth=true,prior=15 "$DATA/hapmap.vcf.gz" \
  --resource:omni,known=false,training=true,truth=true,prior=12 "$DATA/omni.vcf.gz" \
  --resource:1000G,known=false,training=true,truth=false,prior=10 "$DATA/1000g.vcf.gz" \
  --resource:dbsnp,known=true,training=false,truth=false,prior=7 "$DATA/dbsnp.vcf.gz" \
  -O "$OUT/snp.recal" --tranches-file "$OUT/snp.tranches"
run ApplyVQSR.INDEL ApplyVQSR -R "$R" -V "$UP/gg.vcf.gz" -mode INDEL --truth-sensitivity-filter-level 99.0 \
  --recal-file "$UP/indel.recal" --tranches-file "$UP/indel.tranches" -O "$OUT/indel.vcf.gz"
run ApplyVQSR.SNP ApplyVQSR -R "$R" -V "$UP/indel.vcf.gz" -mode SNP --truth-sensitivity-filter-level 99.7 \
  --recal-file "$UP/snp.recal" --tranches-file "$UP/snp.tranches" -O "$OUT/final.vcf.gz"
