#!/usr/bin/env bash
# Fill DIR with the validation inputs from the gatk-rs draft release `validation-data-v1` and check
# them against data.sha256. The draft is a data store, never published, so reading it needs a token
# with write access to the repository (GITHUB_TOKEN with `contents: write` in CI, or `gh auth`).
#
# What it holds (all open access):
#   NA12878.bam[.bai]  1000 Genomes high coverage NA12878 (ERR3239334, GRCh38), chr20:10,000,001-14,000,000,
#                      961,119 reads, cut with `samtools view -b <chr20 BAM> chr20:10000001-14000000`
#   chr20.fasta.gz     GRCh38 chr20 (GRCh38_full_analysis_set_plus_decoy_hla), with .fai and .dict
#   hapmap, omni, 1000g (phase1), mills, axiompoly, dbsnp (138) .vcf.gz[.tbi]
#                      the Broad's GRCh38 VQSR resources, cut to chr20:9,000,001-15,000,000 with bcftools view -r
set -euo pipefail
DIR=${1:?usage: fetch-data.sh DIR}
HERE=$(cd "$(dirname "$0")" && pwd)
mkdir -p "$DIR"
gh release download validation-data-v1 -R "${REPO:-IPNP-BIPN/gatk-rs}" -D "$DIR" --clobber
if command -v sha256sum >/dev/null; then SUM="sha256sum"; else SUM="shasum -a 256"; fi
(cd "$DIR" && $SUM -c "$HERE/data.sha256")
gunzip -f "$DIR/chr20.fasta.gz"
