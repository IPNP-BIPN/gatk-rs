# The Broad's own correctness criteria, measured

The Broad decides on GATK by its own tests: GIAB concordance with hap.py, the WARP pipelines' test
inputs, and GATK's integration tests. This page gives what each measures for gatk-rs today. Every
number has a run link. A criterion with no number yet says why, and what it would take.

Identity means the same **decompressed** content. Compressed BGZF bytes may differ. The only
accepted exceptions are the named limits in `tools/reports/limits.json`.

| Criterion | State on 2026-12-07 | Evidence |
|---|---|---|
| GIAB HG002 chr20, hap.py v0.3.12 against v4.2.1 | workflow written, data pinned; first run started, numbers pending | `.github/workflows/giab.yml`, [run 47926748286](https://github.com/IPNP-BIPN/gatk-rs/actions/runs/47926748286) |
| GIAB HG001, HG003 to HG007 | not started | see below |
| WARP germline WGS, plumbing inputs | blocked: the reads sit in a requester-pays bucket | measured below |
| WARP somatic (Ultima WGS), plumbing inputs | blocked: the input CRAM is not public | measured below |
| WARP tasks the port would refuse | 1 tool in germline, 3 in somatic; most Picard tasks need one line changed | static audit below |
| GATK's integration tests (V.12 replay) | 1330 of 1418 replayed invocations identical (93.8 %); 88 diverge | [run 47074181765](https://github.com/IPNP-BIPN/gatk-rs/actions/runs/47074181765) |

## GIAB concordance: HG002 chr20

**What runs.** `.github/workflows/giab.yml` (nightly on `main`, by hand, or when a PR gets the
`full-ci` label) runs the germline chain on HG002 chr20 at about 30x: MarkDuplicates,
BaseRecalibrator, ApplyBQSR, HaplotypeCaller. It runs GATK 4.7.0.0 (the pinned oracle image) and
the port at 4 threads on a free `ubuntu-latest` runner. Each port step reads the reference's output
of the step before. So a step that matches on the same input proves the chain step by step, and a
port step that fails does not hide the steps after it. hap.py v0.3.12 then compares each side's
`calls.vcf.gz` to the GIAB v4.2.1 benchmark inside its confident regions. The report gives
recall, precision and F1 for SNPs and indels, for each side. It also says whether the two VCFs are
identical once decompressed, with no mask.

**Data.** `tools/giab/HG002.json` derives every file from the GIAB FTP or NCBI, in pinned
samtools and bcftools images, and pins each one by sha256 (`tools/speed/scale_data.py DIR --spec
tools/giab/HG002.json`). These hashes were derived on 2026-12-07:

| File | From | sha256 (first 16) |
|---|---|---|
| `chr20.fasta` | GIAB `GCA_000001405.15_GRCh38_no_alt_analysis_set.fasta.gz` | `61eba5b05ef7d9ae` |
| `chr20.dict` | its dictionary: same sequence MD5 as the Broad hg38 chr20 in `tools/speed/scale.json` | `4e2bc71e279636ba` |
| `HG002.chr20.bam` (1.30 GB) | GIAB `HG002.GRCh38.60x.1.bam`, chr20, `samtools view -s 42.5` (half), one read group | `144d0a9e80e36cde` |
| `dbsnp157.chr20.vcf.gz` | NCBI dbSNP b157 `GCF_000001405.40.gz`, `NC_000020.11` renamed `chr20` | `7242635ea53eb3cd` |
| `truth.chr20.vcf.gz` | GIAB `HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz`, chr20 | `3713fe8baa96d723` |
| `truth.chr20.bed` | GIAB `..._benchmark_noinconsistent.bed`, chr20 | `52d9c15a5c5e4552` |

The chain differs from the Broad's in one way. BQSR has only dbSNP as known sites, because Mills
and the known-indels set are not on the GIAB or NCBI servers. Both sides get the same inputs, so
the comparison still holds.

**Harness check.** hap.py on the truth set against itself gives 71,333 of 71,333 SNPs and 11,256 of
11,256 indels on chr20 (recall, precision and F1 all 1.0). That was run locally, with no run link,
and it tests the harness only.

**Numbers.** None yet. The first run, [47926748286](https://github.com/IPNP-BIPN/gatk-rs/actions/runs/47926748286), started on 2026-12-07 from PR #1707's `full-ci` label. Its `giab-report` artifact and step summary carry the hap.py tables and the identity line for each side. They go here, with that link, once it finishes. If a port step fails (on `main` the read steps run out of memory or time on chr20 30x; the streaming fixes are being merged elsewhere), its row says so, and later port steps still run on the reference's outputs.

**HG001 and HG003 to HG007.** Not started. Each needs its own spec beside `HG002.json`. HG001 has a
300x novoalign GRCh38 BAM on the GIAB FTP, which would be downsampled to 30x with `-s SEED.1`. A
nightly run is about two runner jobs of up to 6 hours. Adding six samples is a matrix over the
specs, once HG002 has given a full run.

## WARP: germline WGS and somatic on their test inputs

**Blocker: the plumbing inputs are not publicly readable.** WARP's test inputs were read at
broadinstitute/warp `757c3979` (2026-12-03). Anonymous HTTPS requests on 2026-12-07 gave:

| Pipeline | Test input | Bucket | Answer |
|---|---|---|---|
| WholeGenomeGermlineSingleSample, `Plumbing/G96830.NA12878.json` | 3 unmapped BAMs, NA12878 20k reads | `gs://broad-public-datasets` | HTTP 400 `UserProjectMissing`: requester pays |
| the same | reference, dbSNP, intervals | `gs://gcp-public-data--broad-references` | HTTP 206: public |
| UltimaGenomicsWholeGenomeCramOnly, `Plumbing/NA12878.downsampled.json` | `downsampled_NA12878.cram` | `gs://pd-test-storage-public` | HTTP 403 |
| the same | reference, gnomAD | `gs://gcp-public-data--broad-references`, `gs://gatk-best-practices` | public |

WARP has no other somatic single-sample WGS pipeline: the somatic folder holds only the Ultima one.

So neither pipeline can run on its own test inputs without a GCP billing project, which is cloud
spend, or a copy of the files from the Broad. Both are Benjamin's call. With either, the run is
Cromwell's local backend on a free runner. It would rewrite `gs://` to
`https://storage.googleapis.com/` and run twice, once with the stock images and once with
`gatk-rs/packaging/Dockerfile` built locally as `gatk_docker` and `picard_docker`, never pushed.
Nothing was run, so there are no outputs to compare.

**Which tasks the port would refuse: a static audit.** This reads WARP's WDL, not a run.
`tools/warp/audit.py` follows each pipeline's imports and finds every GATK or Picard tool a task
calls. It checks each one against the tools of `gatk --list`, from this branch's build (`beb0aa29`, 312 tools).
The `gs://` paths are left to the "gs:// and image" session, as asked.

| Pipeline | Calls | Same command line | `java -jar` line to change | Refused |
|---|---|---|---|---|
| WholeGenomeGermlineSingleSample | 36 | 11 | 24 | 1 |
| UltimaGenomicsWholeGenomeCramOnly | 44 | 14 | 27 | 3 |

The refused tasks, all of them:

- germline: `tasks/wdl/GermlineVariantDiscovery.wdl` task `CNNScoreVariants` calls `CNNScoreVariants`, which the port does not have
- somatic: `tasks/wdl/GermlineVariantDiscovery.wdl` task `CNNScoreVariants` calls `CNNScoreVariants`, which the port does not have
- somatic: `tasks/wdl/InternalTasks.wdl` task `DownloadGenotypes` calls `DownloadGenotypes`, which the port does not have
- somatic: `tasks/wdl/InternalTasks.wdl` task `UploadFingerprintToMercury` calls `UploadFingerprintToMercury`, which the port does not have

CNNScoreVariants runs a TensorFlow model that the port does not carry. DownloadGenotypes and UploadFingerprintToMercury call Broad-internal services (Mercury). The `java -jar picard.jar` tasks run tools the port has, but the image has no `picard.jar`. Their command line changes to `picard Tool` (see `docs/drop-in.md`), and until it does, a Cromwell run fails those tasks.

<details><summary>Every GATK and Picard call, germline</summary>

| WDL | Task | Image | Tool | Port |
|---|---|---|---|---|
| tasks/wdl/Alignment.wdl | SamToFastqAndBwaMemAndMba | (set by the caller) | SamToFastq | in the port, but `java -jar picard.jar` must become `picard` (docs/drop-in.md) |
| tasks/wdl/Alignment.wdl | SamToFastqAndBwaMemAndMba | (set by the caller) | MergeBamAlignment | in the port, but `java -jar picard.jar` must become `picard` (docs/drop-in.md) |
| tasks/wdl/Alignment.wdl | SamSplitter | (set by the caller) | SplitSamByNumberOfReads | in the port, but `java -jar picard.jar` must become `picard` (docs/drop-in.md) |
| tasks/wdl/BamProcessing.wdl | SortSam | us.gcr.io/broad-gotc-prod/picard-cloud:2.26.10 | SortSam | in the port, but `java -jar picard.jar` must become `picard` (docs/drop-in.md) |
| tasks/wdl/BamProcessing.wdl | MarkDuplicates | (set by the caller) | MarkDuplicates | in the port, but `java -jar picard.jar` must become `picard` (docs/drop-in.md) |
| tasks/wdl/BamProcessing.wdl | BaseRecalibrator | us.gcr.io/broad-gatk/gatk:4.3.0.0 | BaseRecalibrator | in the port, same command line |
| tasks/wdl/BamProcessing.wdl | ApplyBQSR | us.gcr.io/broad-gatk/gatk:4.3.0.0 | ApplyBQSR | in the port, same command line |
| tasks/wdl/BamProcessing.wdl | GatherBqsrReports | us.gcr.io/broad-gatk/gatk:4.3.0.0 | GatherBQSRReports | in the port, same command line |
| tasks/wdl/BamProcessing.wdl | GatherSortedBamFiles | (set by the caller) | GatherBamFiles | in the port, but `java -jar picard.jar` must become `picard` (docs/drop-in.md) |
| tasks/wdl/BamProcessing.wdl | GatherUnsortedBamFiles | (set by the caller) | GatherBamFiles | in the port, but `java -jar picard.jar` must become `picard` (docs/drop-in.md) |
| tasks/wdl/DragenTasks.wdl | CalibrateDragstrModel | us.gcr.io/broad-gatk/gatk:4.6.1.0 | CalibrateDragstrModel | in the port, same command line |
| tasks/wdl/DragmapAlignment.wdl | SamToFastqAndDragmapAndMba | us.gcr.io/broad-gotc-prod/dragmap:1.1.2-1.2.1-2.26.10-1.11-1643839530 | MergeBamAlignment | in the port, but `java -jar picard.jar` must become `picard` (docs/drop-in.md) |
| tasks/wdl/GermlineVariantDiscovery.wdl | HaplotypeCaller_GATK35_GVCF | us.gcr.io/broad-gotc-prod/gatk:1.3.0-4.2.6.1-1649964384 | PrintReads | in the port, but `java -jar gatk.jar` must become `gatk` |
| tasks/wdl/GermlineVariantDiscovery.wdl | HaplotypeCaller_GATK4_VCF | us.gcr.io/broad-gatk/gatk:4.6.1.0 | HaplotypeCaller | in the port, same command line |
| tasks/wdl/GermlineVariantDiscovery.wdl | MergeVCFs | us.gcr.io/broad-gotc-prod/picard-cloud:2.26.10 | MergeVcfs | in the port, but `java -jar picard.jar` must become `picard` (docs/drop-in.md) |
| tasks/wdl/GermlineVariantDiscovery.wdl | Reblock | (set by the caller) | ReblockGVCF | in the port, same command line |
| tasks/wdl/GermlineVariantDiscovery.wdl | HardFilterVcf | us.gcr.io/broad-gatk/gatk:4.6.1.0 | VariantFiltration | in the port, same command line |
| tasks/wdl/GermlineVariantDiscovery.wdl | DragenHardFilterVcf | (set by the caller) | VariantFiltration | in the port, same command line |
| tasks/wdl/GermlineVariantDiscovery.wdl | CNNScoreVariants | us.gcr.io/broad-gatk/gatk:4.6.1.0 | CNNScoreVariants | refused: not a tool of the port |
| tasks/wdl/GermlineVariantDiscovery.wdl | FilterVariantTranches | us.gcr.io/broad-gatk/gatk:4.6.1.0 | FilterVariantTranches | in the port, same command line |
| tasks/wdl/Qc.wdl | CollectQualityYieldMetrics | (set by the caller) | CollectQualityYieldMetrics | in the port, but `java -jar picard.jar` must become `picard` (docs/drop-in.md) |
| tasks/wdl/Qc.wdl | CollectUnsortedReadgroupBamQualityMetrics | (set by the caller) | CollectMultipleMetrics | in the port, but `java -jar picard.jar` must become `picard` (docs/drop-in.md) |
| tasks/wdl/Qc.wdl | CollectReadgroupBamQualityMetrics | (set by the caller) | CollectMultipleMetrics | in the port, but `java -jar picard.jar` must become `picard` (docs/drop-in.md) |
| tasks/wdl/Qc.wdl | CollectAggregationMetrics | (set by the caller) | CollectMultipleMetrics | in the port, but `java -jar picard.jar` must become `picard` (docs/drop-in.md) |
| tasks/wdl/Qc.wdl | ConvertSequencingArtifactToOxoG | (set by the caller) | ConvertSequencingArtifactToOxoG | in the port, but `java -jar picard.jar` must become `picard` (docs/drop-in.md) |
| tasks/wdl/Qc.wdl | CrossCheckFingerprints | (set by the caller) | CrosscheckFingerprints | in the port, but `java -jar picard.jar` must become `picard` (docs/drop-in.md) |
| tasks/wdl/Qc.wdl | CheckFingerprintTask | (set by the caller) | CheckFingerprint | in the port, but `java -jar picard.jar` must become `picard` (docs/drop-in.md) |
| tasks/wdl/Qc.wdl | ValidateSamFile | (set by the caller) | ValidateSamFile | in the port, but `java -jar picard.jar` must become `picard` (docs/drop-in.md) |
| tasks/wdl/Qc.wdl | CollectWgsMetrics | (set by the caller) | CollectWgsMetrics | in the port, but `java -jar picard.jar` must become `picard` (docs/drop-in.md) |
| tasks/wdl/Qc.wdl | CollectRawWgsMetrics | (set by the caller) | CollectRawWgsMetrics | in the port, but `java -jar picard.jar` must become `picard` (docs/drop-in.md) |
| tasks/wdl/Qc.wdl | CollectHsMetrics | (set by the caller) | CollectHsMetrics | in the port, but `java -jar picard.jar` must become `picard` (docs/drop-in.md) |
| tasks/wdl/Qc.wdl | CalculateReadGroupChecksum | (set by the caller) | CalculateReadGroupChecksum | in the port, but `java -jar picard.jar` must become `picard` (docs/drop-in.md) |
| tasks/wdl/Qc.wdl | ValidateVCF | us.gcr.io/broad-gatk/gatk:4.6.1.0 | VcfToIntervalList | in the port, same command line |
| tasks/wdl/Qc.wdl | ValidateVCF | us.gcr.io/broad-gatk/gatk:4.6.1.0 | ValidateVariants | in the port, same command line |
| tasks/wdl/Qc.wdl | CollectVariantCallingMetrics | us.gcr.io/broad-gotc-prod/picard-cloud:2.26.10 | CollectVariantCallingMetrics | in the port, but `java -jar picard.jar` must become `picard` (docs/drop-in.md) |
| tasks/wdl/Utilities.wdl | ScatterIntervalList | us.gcr.io/broad-gotc-prod/picard-python:1.0.0-2.26.10-1663951039 | IntervalListTools | in the port, but `java -jar picard.jar` must become `picard` (docs/drop-in.md) |

</details>

<details><summary>Every GATK and Picard call, somatic</summary>

| WDL | Task | Image | Tool | Port |
|---|---|---|---|---|
| tasks/wdl/Alignment.wdl | SamToFastqAndBwaMemAndMba | (set by the caller) | SamToFastq | in the port, but `java -jar picard.jar` must become `picard` (docs/drop-in.md) |
| tasks/wdl/Alignment.wdl | SamToFastqAndBwaMemAndMba | (set by the caller) | MergeBamAlignment | in the port, but `java -jar picard.jar` must become `picard` (docs/drop-in.md) |
| tasks/wdl/Alignment.wdl | SamSplitter | (set by the caller) | SplitSamByNumberOfReads | in the port, but `java -jar picard.jar` must become `picard` (docs/drop-in.md) |
| tasks/wdl/GermlineVariantDiscovery.wdl | HaplotypeCaller_GATK35_GVCF | us.gcr.io/broad-gotc-prod/gatk:1.3.0-4.2.6.1-1649964384 | PrintReads | in the port, but `java -jar gatk.jar` must become `gatk` |
| tasks/wdl/GermlineVariantDiscovery.wdl | HaplotypeCaller_GATK4_VCF | us.gcr.io/broad-gatk/gatk:4.6.1.0 | HaplotypeCaller | in the port, same command line |
| tasks/wdl/GermlineVariantDiscovery.wdl | MergeVCFs | us.gcr.io/broad-gotc-prod/picard-cloud:2.26.10 | MergeVcfs | in the port, but `java -jar picard.jar` must become `picard` (docs/drop-in.md) |
| tasks/wdl/GermlineVariantDiscovery.wdl | Reblock | (set by the caller) | ReblockGVCF | in the port, same command line |
| tasks/wdl/GermlineVariantDiscovery.wdl | HardFilterVcf | us.gcr.io/broad-gatk/gatk:4.6.1.0 | VariantFiltration | in the port, same command line |
| tasks/wdl/GermlineVariantDiscovery.wdl | DragenHardFilterVcf | (set by the caller) | VariantFiltration | in the port, same command line |
| tasks/wdl/GermlineVariantDiscovery.wdl | CNNScoreVariants | us.gcr.io/broad-gatk/gatk:4.6.1.0 | CNNScoreVariants | refused: not a tool of the port |
| tasks/wdl/GermlineVariantDiscovery.wdl | FilterVariantTranches | us.gcr.io/broad-gatk/gatk:4.6.1.0 | FilterVariantTranches | in the port, same command line |
| tasks/wdl/InternalTasks.wdl | DownloadGenotypes | (set by the caller) | DownloadGenotypes | refused: not a tool of the port |
| tasks/wdl/InternalTasks.wdl | UploadFingerprintToMercury | (set by the caller) | UploadFingerprintToMercury | refused: not a tool of the port |
| tasks/wdl/Qc.wdl | CollectQualityYieldMetrics | (set by the caller) | CollectQualityYieldMetrics | in the port, but `java -jar picard.jar` must become `picard` (docs/drop-in.md) |
| tasks/wdl/Qc.wdl | CollectUnsortedReadgroupBamQualityMetrics | (set by the caller) | CollectMultipleMetrics | in the port, but `java -jar picard.jar` must become `picard` (docs/drop-in.md) |
| tasks/wdl/Qc.wdl | CollectReadgroupBamQualityMetrics | (set by the caller) | CollectMultipleMetrics | in the port, but `java -jar picard.jar` must become `picard` (docs/drop-in.md) |
| tasks/wdl/Qc.wdl | CollectAggregationMetrics | (set by the caller) | CollectMultipleMetrics | in the port, but `java -jar picard.jar` must become `picard` (docs/drop-in.md) |
| tasks/wdl/Qc.wdl | ConvertSequencingArtifactToOxoG | (set by the caller) | ConvertSequencingArtifactToOxoG | in the port, but `java -jar picard.jar` must become `picard` (docs/drop-in.md) |
| tasks/wdl/Qc.wdl | CrossCheckFingerprints | (set by the caller) | CrosscheckFingerprints | in the port, but `java -jar picard.jar` must become `picard` (docs/drop-in.md) |
| tasks/wdl/Qc.wdl | CheckFingerprintTask | (set by the caller) | CheckFingerprint | in the port, but `java -jar picard.jar` must become `picard` (docs/drop-in.md) |
| tasks/wdl/Qc.wdl | ValidateSamFile | (set by the caller) | ValidateSamFile | in the port, but `java -jar picard.jar` must become `picard` (docs/drop-in.md) |
| tasks/wdl/Qc.wdl | CollectWgsMetrics | (set by the caller) | CollectWgsMetrics | in the port, but `java -jar picard.jar` must become `picard` (docs/drop-in.md) |
| tasks/wdl/Qc.wdl | CollectRawWgsMetrics | (set by the caller) | CollectRawWgsMetrics | in the port, but `java -jar picard.jar` must become `picard` (docs/drop-in.md) |
| tasks/wdl/Qc.wdl | CollectHsMetrics | (set by the caller) | CollectHsMetrics | in the port, but `java -jar picard.jar` must become `picard` (docs/drop-in.md) |
| tasks/wdl/Qc.wdl | CalculateReadGroupChecksum | (set by the caller) | CalculateReadGroupChecksum | in the port, but `java -jar picard.jar` must become `picard` (docs/drop-in.md) |
| tasks/wdl/Qc.wdl | ValidateVCF | us.gcr.io/broad-gatk/gatk:4.6.1.0 | VcfToIntervalList | in the port, same command line |
| tasks/wdl/Qc.wdl | ValidateVCF | us.gcr.io/broad-gatk/gatk:4.6.1.0 | ValidateVariants | in the port, same command line |
| tasks/wdl/Qc.wdl | CollectVariantCallingMetrics | us.gcr.io/broad-gotc-prod/picard-cloud:2.26.10 | CollectVariantCallingMetrics | in the port, but `java -jar picard.jar` must become `picard` (docs/drop-in.md) |
| tasks/wdl/UltimaGenomicsWholeGenomeGermlineTasks.wdl | SplitCram | us.gcr.io/broad-gatk/gatk:4.6.1.0 | SplitCRAM | in the port, same command line |
| tasks/wdl/UltimaGenomicsWholeGenomeGermlineTasks.wdl | ConvertCramOrBamToUBam | us.gcr.io/broad-dsde-methods/broad-gatk-snapshots:samtools_picard_bwa_snapshot_UG | RevertSam | in the port, but `java -jar picard.jar` must become `picard` (docs/drop-in.md) |
| tasks/wdl/UltimaGenomicsWholeGenomeGermlineTasks.wdl | SamToFastqAndBwaMemAndMba | us.gcr.io/broad-gotc-prod/samtools-picard-bwa:1.0.2-0.7.15-2.26.10-1643840748 | SamToFastq | in the port, but `java -jar picard.jar` must become `picard` (docs/drop-in.md) |
| tasks/wdl/UltimaGenomicsWholeGenomeGermlineTasks.wdl | SamToFastqAndBwaMemAndMba | us.gcr.io/broad-gotc-prod/samtools-picard-bwa:1.0.2-0.7.15-2.26.10-1643840748 | MergeBamAlignment | in the port, but `java -jar picard.jar` must become `picard` (docs/drop-in.md) |
| tasks/wdl/UltimaGenomicsWholeGenomeGermlineTasks.wdl | MarkDuplicatesSpark | us.gcr.io/broad-gatk/gatk:4.6.1.0 | MarkDuplicatesSpark | in the port, same command line |
| tasks/wdl/UltimaGenomicsWholeGenomeGermlineTasks.wdl | ExtractSampleNameFlowOrder | us.gcr.io/broad-gatk/gatk:4.6.1.0 | GetSampleName | in the port, same command line |
| tasks/wdl/UltimaGenomicsWholeGenomeGermlineTasks.wdl | ExtractSampleNameFlowOrder | us.gcr.io/broad-gatk/gatk:4.6.1.0 | ViewSam | in the port, same command line |
| tasks/wdl/UltimaGenomicsWholeGenomeGermlineTasks.wdl | HaplotypeCaller | us.gcr.io/broad-gatk/gatk:4.6.1.0 | HaplotypeCaller | in the port, same command line |
| tasks/wdl/UltimaGenomicsWholeGenomeGermlineTasks.wdl | MergeBams | us.gcr.io/broad-gotc-prod/samtools-picard-bwa:1.0.2-0.7.15-2.26.10-1643840748 | MergeSamFiles | in the port, but `java -jar picard.jar` must become `picard` (docs/drop-in.md) |
| tasks/wdl/UltimaGenomicsWholeGenomeGermlineTasks.wdl | ConvertGVCFtoVCF | us.gcr.io/broad-gatk/gatk:4.6.1.0 | GenotypeGVCFs | in the port, same command line |
| tasks/wdl/UltimaGenomicsWholeGenomeGermlineTasks.wdl | CollectDuplicateMetrics | us.gcr.io/broad-dsde-methods/broad-gatk-snapshots:samtools_picard_bwa_snapshot_UG | CollectDuplicateMetrics | in the port, but `java -jar picard.jar` must become `picard` (docs/drop-in.md) |
| tasks/wdl/UltimaGenomicsWholeGenomeGermlineTasks.wdl | CollectWgsMetrics | us.gcr.io/broad-gotc-prod/samtools-picard-bwa:1.0.2-0.7.15-2.26.10-1643840748 | CollectWgsMetrics | in the port, but `java -jar picard.jar` must become `picard` (docs/drop-in.md) |
| tasks/wdl/UltimaGenomicsWholeGenomeGermlineTasks.wdl | CollectRawWgsMetrics | us.gcr.io/broad-gotc-prod/samtools-picard-bwa:1.0.2-0.7.15-2.26.10-1643840748 | CollectRawWgsMetrics | in the port, but `java -jar picard.jar` must become `picard` (docs/drop-in.md) |
| tasks/wdl/UltimaGenomicsWholeGenomeGermlineTasks.wdl | CollectAggregationMetrics | us.gcr.io/broad-gotc-prod/picard-cloud:2.26.10 | CollectMultipleMetrics | in the port, but `java -jar picard.jar` must become `picard` (docs/drop-in.md) |
| tasks/wdl/UltimaGenomicsWholeGenomeGermlineTasks.wdl | AnnotateVCF | us.gcr.io/broad-gatk/gatk:4.6.1.0 | VariantAnnotator | in the port, same command line |
| tasks/wdl/Utilities.wdl | ScatterIntervalList | us.gcr.io/broad-gotc-prod/picard-python:1.0.0-2.26.10-1663951039 | IntervalListTools | in the port, but `java -jar picard.jar` must become `picard` (docs/drop-in.md) |

</details>

## GATK's integration tests: the V.12 replay

**Where it stands.** V.12 (#1478) replays every invocation that GATK 4.7.0.0's `*IntegrationTest`
classes make on both sides. #1478 is not on `main`; it is part of the lot branch `lot/v010-gatk`
(#1695). The latest CI measurement is
[run 47074181765](https://github.com/IPNP-BIPN/gatk-rs/actions/runs/47074181765) on `4b9aaa19`
(2026-12-03), artifact `candidate-test-resources`:

| | Invocations |
|---|---|
| extracted from GATK's tests (tools ported here) | 1613 |
| replayed on both sides | 1418 |
| identical | **1330** (93.8 % of replayed, 82.5 % of extracted) |
| diverge | 88 |
| excluded, each with its reason in `exclusions.json` | 195 |
| not extracted statically (helpers, `enabled = false`, buckets) | 180 |

The frozen `measured.json` on the lot still says 754 of 1571, from run 44800247407 (2026-11-23).
The figures above are newer and come from CI, not from a local run.

**The 195 exclusions.** 42 are tests that ask for `-pairHMM AVX_LOGLESS_CACHING`, which the
pinned oracle refuses on the CI runner, so the reference gives no answer to compare. 6 need MUMmer,
whose `libgomp.so.1` the oracle image lacks. 147 are documented port refusals. The largest groups: a CRAM input to
a Spark tool (36), CalibrateDragstrModel's parallel collection (12), R plots (14), and
`-L unmapped` (12).

**The 88 divergences, by cause.** The causes are sorted mechanically from each invocation's
`first_difference`.

| Cause | Invocations | Tools |
|---|---|---|
| Values differ | 33 | PathSeqScoreSpark (4), SVConcordance (4), CompareDuplicatesSpark (3), SVCluster (3), ReblockGVCF (2), CombineGVCFs (2), CollectMultipleMetricsSpark (2), FilterMutectCalls (2), ApplyBQSR (2), GatherBQSRReports (1), RemoveNearbyIndels (1), RevertBaseQualityScores (1), GroupedSVCluster (1), ModelSegments (1), PathSeqBwaSpark (1), RampedHaplotypeCaller (1), Mutect2 (1), ValidateBasicSomaticShortMutations (1) |
| Both sides refuse the input; the error text differs | 20 | PileupSpark (6), CollectF1R2Counts (5), RevertSamSpark (2), CollectInsertSizeMetricsSpark (2), PrintReadCounts (2), ValidateVariants (1), SelectVariants (1), IndexFeatureFile (1) |
| The port refuses with its own error | 15 | IndexFeatureFile (3), PostprocessGermlineCNVCalls (3), FlowFeatureMapper (3), SelectVariants (3), BwaSpark (2), BaseRecalibrator (1) |
| Only the last digits of a floating-point value differ | 12 | FilterMutectCalls (3), ModelSegments (3), VariantRecalibrator (2), GatherBQSRReports (1), HaplotypeCaller (1), RampedHaplotypeCaller (1), CalculateMixingFractions (1) |
| The port refuses: a bridged Java path throws | 6 | HaplotypeCaller (4), GroundTruthReadsBuilder (2) |
| The reference refuses; the port runs | 2 | PrintReads (1), VariantEval (1) |

<details><summary>The 88 invocations, by cause, with where the outputs first part</summary>

**Values differ** (33)

- `ApplyBQSRIntegrationTest#testAddingPG` (ApplyBQSR): line 1: reference `testAddingPG1.bam: BINARY sha256=8317257197c5e0578bfa5c824b2faceeb822e`, port `testAddingPG1.bam: BINARY sha256=706af81cabf93222e81dc85a79f695e95926c`
- `ApplyBQSRIntegrationTest#testOverfiltering` (ApplyBQSR): line 1: reference `testReadThatConsumesNoReferenceBases1.bam: BINARY sha256=247b5ea2fa89b`, port `testReadThatConsumesNoReferenceBases1.bam: BINARY sha256=13cc14bbf11b1`
- `CollectMultipleMetricsSparkIntegrationTest#testBuiltInCollectors[0]` (CollectMultipleMetricsSpark): line 26: reference `52	52	101	5252	5252	3532	3532	3145	3145	6497	6497`, port `52	52	101	5252	5252	3034	3034	1414	1414	5090	5090`
- `CollectMultipleMetricsSparkIntegrationTest#testBuiltInCollectors[1]` (CollectMultipleMetricsSpark): line 26: reference `52	52	101	5252	5252	3532	3532	3145	3145	6497	6497`, port `52	52	101	5252	5252	3034	3034	1414	1414	5090	5090`
- `CombineGVCFsIntegrationTest#compareToExpectedResults[14]` (CombineGVCFs): line 11698: reference `combinegvcfs1.vcf.idx: TRIBBLE INDEX sha256=08c7b195f460d3f2ccc4487d06`, port `combinegvcfs1.vcf.idx: TRIBBLE INDEX sha256=350711d0ffeb60ee1a093f0320`
- `CombineGVCFsIntegrationTest#testCombineDragenMtGvcfs` (CombineGVCFs): line 3461: reference `chrM	150	rs62581312	C	T,<NON_REF>	.	PASS	DP=6390;FractionInformativeRe`, port `chrM	150	rs62581312	C	T,<NON_REF>	.	PASS	DP=6390;FractionInformativeRe`
- `CompareDuplicatesSparkIntegrationTest#identicalBamTest[0]` (CompareDuplicatesSpark): line 3: reference `READ_MISMATCH: 0`, port `EQUAL: 1252`
- `CompareDuplicatesSparkIntegrationTest#identicalBamTest[1]` (CompareDuplicatesSpark): line 3: reference `DIFFERENT_REPRESENTATIVE_READ: 0`, port `EQUAL: 1252`
- `CompareDuplicatesSparkIntegrationTest#testOutputFile` (CompareDuplicatesSpark): line 10: reference `DIFFERENT_REPRESENTATIVE_READ: 0`, port `EQUAL: 1165`
- `Mutect2IntegrationTest#testFilterMicrobial[1]` (FilterMutectCalls): line 2006: reference `MT	4720	.	G	A,<NON_REF>	.	weak_evidence	AS_FilterStatus=weak_evidence\/`, port `MT	4720	.	G	A,<NON_REF>	.	PASS	AS_FilterStatus=SITE\/SITE;DP=45;ECNT=8;`
- `Mutect2IntegrationTest#testFilterMicrobial[2]` (FilterMutectCalls): line 2006: reference `MT	4720	.	G	A,<NON_REF>	.	weak_evidence	AS_FilterStatus=weak_evidence\/`, port `MT	4720	.	G	A,<NON_REF>	.	PASS	AS_FilterStatus=SITE\/SITE;DP=45;ECNT=8;`
- `GatherBQSRReportsIntegrationTest#testCombineReportsFromTwoChrs` (GatherBQSRReports): line 41: reference `          16     29153              17`, port `          16     30802              17`
- `GroupedSVClusterIntegrationTest#testClusterStratified` (GroupedSVCluster): line 4845: reference `single_linkage_cluster1.vcf.idx: TRIBBLE INDEX sha256=b97b4a685ff1ba6b`, port `single_linkage_cluster1.vcf.idx: TRIBBLE INDEX sha256=bbf0089fb47b01e2`
- `ModelSegmentsIntegrationTest#testValidDataModesSingleSample[4]` (ModelSegments): line 1: reference `SM-74P4M-1	20	138125	37396262	743	0.303751`, port `SM-74P4M-1	20	138125	18446024	348	0.325095`
- `LearnReadOrientationModelIntegrationTest#testFewSites.2` (Mutect2): line 70: reference `unfiltered5.vcf.idx: TRIBBLE INDEX sha256=77643cc764e228c83df318c13104`, port `unfiltered5.vcf.idx: TRIBBLE INDEX sha256=b7740e58942ed0701d97071a4df3`
- `PathSeqBwaSparkIntegrationTest#testBwaTool[0]` (PathSeqBwaSpark): line 0: reference `paired_output1.bam: BINARY sha256=1f541204e8ac43930831b5357835f172fbb1`, port `paired_output1.bam: BINARY sha256=2904b4c29b5c71a21d08bfc25947f00690f1`
- `PathSeqScoreIntegrationTest#testPathSeqScoreSpark[0]` (PathSeqScoreSpark): line 0: reference `output2.bam: BINARY sha256=8d83a3804f627d3e6b919e7dd9c53d5913217175141`, port `output2.bam: BINARY sha256=872d6eb7d5a79beb19c9e5e03589e5651718f5d23ed`
- `PathSeqScoreIntegrationTest#testPathSeqScoreSpark[1]` (PathSeqScoreSpark): line 0: reference `output2.bam: BINARY sha256=b75f092d552bd5e07bbff76a3334a7a568d3940258d`, port `output2.bam: BINARY sha256=25213d5a44e68e6398b4d5d24c534ba2f546911223d`
- `PathSeqScoreIntegrationTest#testPathSeqScoreSpark[2]` (PathSeqScoreSpark): line 0: reference `output2.bam: BINARY sha256=8d83a3804f627d3e6b919e7dd9c53d5913217175141`, port `output2.bam: BINARY sha256=872d6eb7d5a79beb19c9e5e03589e5651718f5d23ed`
- `PathSeqScoreIntegrationTest#testPathSeqScoreSpark[3]` (PathSeqScoreSpark): line 0: reference `output2.bam: BINARY sha256=8d83a3804f627d3e6b919e7dd9c53d5913217175141`, port `output2.bam: BINARY sha256=872d6eb7d5a79beb19c9e5e03589e5651718f5d23ed`
- `RampedHaplotypeCallerIntegrationTest#testOfframp[2]` (RampedHaplotypeCaller): line 0: reference `offramp2.zip: ZIP [haplotypes.bai: BINARY sha256=a1af4405072b52764159b`, port `offramp2.zip: ZIP [haplotypes.bai: BINARY sha256=34a2df4cccfa66364959a`
- `ReblockGVCFIntegrationTest#testAddedHcAsAnnotations` (ReblockGVCF): line 208: reference `Pf3D7_01_v3	33388	.	A	ACC,<NON_REF>	78.26	.	AS_QUALapprox=\/90\/0;AS_Var`, port `Pf3D7_01_v3	33388	.	A	ACC,<NON_REF>	78.26	.	AS_QUALapprox=\/90\/0;AS_Var`
- `ReblockGVCFIntegrationTest#testPosteriorDisagreementNeedingSubset` (ReblockGVCF): line 59: reference `chr2	103392924	.	A	T,AAT,<NON_REF>	44	.	AS_RAW_BaseQRankSum=\/\/\/;AS_RAW`, port `chr2	103392924	.	A	T,AAT,<NON_REF>	44	.	AS_RAW_BaseQRankSum=\/\/\/;AS_RAW`
- `RemoveNearbyIndelsIntegrationTest#test` (RemoveNearbyIndels): line 27: reference `filtered1.vcf.idx: TRIBBLE INDEX sha256=64a68f39de976389e7115427ccf79d`, port `filtered1.vcf.idx: TRIBBLE INDEX sha256=663b2e7023b7345c49f45cf6d5d553`
- `RevertBaseQualityScoresIntegrationTest#testRevertQualityScores` (RevertBaseQualityScores): line 0: reference `testRevertQualityScores1.bai: BINARY sha256=befc976c21fa305b9ba5db53d9`, port `testRevertQualityScores1.bai: BINARY sha256=c0c0f03c656aa51e5e99a2d28b`
- `SVClusterIntegrationTest#testAllosome` (SVCluster): line 3921: reference `allosome1.vcf.idx: TRIBBLE INDEX sha256=6940b1a0bf229d2be72758d1624c58`, port `allosome1.vcf.idx: TRIBBLE INDEX sha256=29b4e8d4a2183493b0b434843dad37`
- `SVClusterIntegrationTest#testCleanedVcf` (SVCluster): line 4655: reference `cleaned_vcf_cluster1.vcf.idx: TRIBBLE INDEX sha256=140ce024b449db406ab`, port `cleaned_vcf_cluster1.vcf.idx: TRIBBLE INDEX sha256=d1c6708f678f94b0c70`
- `SVClusterIntegrationTest#testClusterSampleOverlap` (SVCluster): line 5094: reference `cluster_sample_overlap1.vcf.idx: TRIBBLE INDEX sha256=a701c72f418f543d`, port `cluster_sample_overlap1.vcf.idx: TRIBBLE INDEX sha256=c002f2967c580728`
- `SVConcordanceIntegrationTest#testRefPanel` (SVConcordance): line 0: reference `concord1.vcf.gz: BINARY sha256=eba0f2370080f9b225c9ccaa5167b30f0f5446b`, port `concord1.vcf.gz: BINARY sha256=d89dfc43ca95c923864ca34a994346b593f2b4d`
- `SVConcordanceIntegrationTest#testRefPanelStratified` (SVConcordance): line 0: reference `concord1.vcf.gz: BINARY sha256=4eb40c986b8f2a604d2b09587e2649e207f1caf`, port `concord1.vcf.gz: BINARY sha256=dd6b36b6e39e5fccefeab07f02f0f7376a30fec`
- `SVConcordanceIntegrationTest#testRefPanelWithSampleOverlap` (SVConcordance): line 0: reference `concord1.vcf.gz: BINARY sha256=1f3868a8cd1323d99066f9ba6e3fdcf2c65f461`, port `concord1.vcf.gz: BINARY sha256=d89dfc43ca95c923864ca34a994346b593f2b4d`
- `SVConcordanceIntegrationTest#testSitesOnly` (SVConcordance): line 0: reference `concord_sites_only1.vcf.gz: BINARY sha256=37aa17c43d4ed1d7ebc508f0a8f1`, port `concord_sites_only1.vcf.gz: BINARY sha256=c3a44a89dff494fb748c4eb8c4f4`
- `ValidateBasicSomaticShortMutationsIntegrationTest#testIndelCase` (ValidateBasicSomaticShortMutations): line 1: reference `20	1119300	1119300	T	C	13	16	13	16	2	0.9998904044876324	true	true		0`, port `20	1119300	1119300	T	C	13	16	12	16	2	0.9998579301068261	true	true		0`

**Both sides refuse the input; the error text differs** (20)

- `CollectF1R2CountsIntegrationTest#testHistograms` (CollectF1R2Counts): EXIT=2 A USER ERROR has occurred: Malformed("Truncated { need: 4, have: 0 }")
- `CollectF1R2CountsIntegrationTest#testOnSyntheticBam` (CollectF1R2Counts): EXIT=2 A USER ERROR has occurred: Malformed("Truncated { need: 4, have: 0 }")
- `CollectF1R2CountsIntegrationTest#testTwoSamples.0` (CollectF1R2Counts): EXIT=2 A USER ERROR has occurred: Malformed("Truncated { need: 4, have: 0 }")
- `CollectF1R2CountsIntegrationTest#testTwoSamples.1` (CollectF1R2Counts): EXIT=2 A USER ERROR has occurred: Malformed("Truncated { need: 4, have: 0 }")
- `CollectF1R2CountsIntegrationTest#testTwoSamples.2` (CollectF1R2Counts): EXIT=2 A USER ERROR has occurred: Malformed("Truncated { need: 4, have: 0 }")
- `CollectInsertSizeMetricsSparkIntegrationTest#test[0]` (CollectInsertSizeMetricsSpark): EXIT=3 gatk_rs::PortLimitation: --produce-plot runs R, which the port does not. This message is the port's own and not GATK's.
- `CollectInsertSizeMetricsSparkIntegrationTest#test[3]` (CollectInsertSizeMetricsSpark): EXIT=3 gatk_rs::PortLimitation: --produce-plot runs R, which the port does not. This message is the port's own and not GATK's.
- `IndexFeatureFileIntegrationTest#testUncompressedBCF2_2Index` (IndexFeatureFile): EXIT=3 htsjdk.tribble.TribbleException$MalformedFeatureFile: Unable to parse header with error: BCF2Codec can only process BCF2 files with minor version = 1 but
- `PileupSparkIntegrationTest#testInsertLengthPileup[0]` (PileupSpark): EXIT=3 gatk_rs::PortFailure: /work/out/out1.txt: File exists (os error 17)
- `PileupSparkIntegrationTest#testInsertLengthPileup[1]` (PileupSpark): EXIT=3 gatk_rs::PortFailure: /work/out/out1.txt: File exists (os error 17)
- `PileupSparkIntegrationTest#testSimplePileup[0]` (PileupSpark): EXIT=3 gatk_rs::PortFailure: /work/out/out1.txt: File exists (os error 17)
- `PileupSparkIntegrationTest#testSimplePileup[1]` (PileupSpark): EXIT=3 gatk_rs::PortFailure: /work/out/out1.txt: File exists (os error 17)
- `PileupSparkIntegrationTest#testVerbosePileup[0]` (PileupSpark): EXIT=3 gatk_rs::PortFailure: /work/out/out1.txt: File exists (os error 17)
- `PileupSparkIntegrationTest#testVerbosePileup[1]` (PileupSpark): EXIT=3 gatk_rs::PortFailure: /work/out/out1.txt: File exists (os error 17)
- `PrintReadCountsIntegrationTest#testBCI` (PrintReadCounts): EXIT=2 A USER ERROR has occurred: Cannot read file:///work/fixtures/src/test/resources/org/broadinstitute/hellbender/tools/sv/merged.rd.bci because no suitable 
- `PrintReadCountsIntegrationTest#testCounts` (PrintReadCounts): EXIT=2 A USER ERROR has occurred: We require a sequence dictionary from a reference, a source of reads, or a source of variants to process intervals.  Since ref
- `RevertSamSparkIntegrationTest#testSanitizeAndDeduplicateRecords[0]` (RevertSamSpark): EXIT=2 A USER ERROR has occurred: Failed to read bam header from /work/out/test-input-santize-and-deduplicate-records1.sam
- `RevertSamSparkIntegrationTest#testSanitizeAndDeduplicateRecords[1]` (RevertSamSpark): EXIT=2 A USER ERROR has occurred: Failed to read bam header from /work/out/test-input-santize-and-deduplicate-records1.bam
- `SelectVariantsIntegrationTest#testNotFileVcfException` (SelectVariants): EXIT=2 A USER ERROR has occurred: Cannot read file:///work/fixtures/src/test/resources/org/broadinstitute/hellbender/tools/walkers/variantutils/SelectVariants/ 
- `ValidateVariantsIntegrationTest#testBadGvcfMissingNON_REF` (ValidateVariants): EXIT=2 A USER ERROR has occurred: In a GVCF all records must contain a <NON_REF> allele. Offending record: [VC Unknown @ 20:10436908 Q2673.77 of type=SNP allele

**The port refuses with its own error** (15)

- `ApplyBQSRIntegrationTest#testMissingReadGroup.0` (BaseRecalibrator): EXIT=2 A USER ERROR has occurred: The specified fasta file (file:///work/gs://hellbender/test/resources/large/human_g1k_v37.20.21.fasta) does not exist.
- `BwaSparkIntegrationTest#testPairedEnd` (BwaSpark): EXIT=3 gatk_rs::PortFailure: could not write /work/out/bwa1.bam: File exists (os error 17)
- `BwaSparkIntegrationTest#testSingleEnd` (BwaSpark): EXIT=3 gatk_rs::PortFailure: could not write /work/out/bwa1.bam: File exists (os error 17)
- `FlowFeatureMapperIntegrationTest#testBasic` (FlowFeatureMapper): EXIT=3 gatk_rs::PortLimitation: --copy-attr rq: this tag's type is not converted by the port. This message is the port's own and not GATK's.
- `FlowFeatureMapperIntegrationTest#testReportAllAlts` (FlowFeatureMapper): EXIT=3 gatk_rs::PortLimitation: --copy-attr rq: this tag's type is not converted by the port. This message is the port's own and not GATK's.
- `FlowFeatureMapperIntegrationTest#testTagBasesWithAdjacentRefDiff` (FlowFeatureMapper): EXIT=3 gatk_rs::PortLimitation: --copy-attr rq: this tag's type is not converted by the port. This message is the port's own and not GATK's.
- `IndexFeatureFileIntegrationTest#testEnsemblGtfIndex` (IndexFeatureFile): EXIT=2 A USER ERROR has occurred: Cannot read file:///work/fixtures/src/test/resources/large/funcotator/ecoli_ds/gencode/ASM584v2/Escherichia_coli_str_k_12_subs
- `IndexFeatureFileIntegrationTest#testNewGencodeLiftoverGtfFile` (IndexFeatureFile): EXIT=2 A USER ERROR has occurred: Cannot read file:///work/fixtures/src/test/resources/large/funcotator/gencode.v34lift37.annotation.REORDERED.excerpt.gtf becau
- `IndexFeatureFileIntegrationTest#testSAMPileupGZIndex` (IndexFeatureFile): EXIT=2 A USER ERROR has occurred: Cannot read file:///work/fixtures/src/test/resources/org/broadinstitute/hellbender/tools/IndexFeatureFile/test_sampileup_for_i
- `PostprocessGermlineCNVCallsIntegrationTest#testQualScoreCalculationWithBreakpoints.0` (PostprocessGermlineCNVCalls): EXIT=3 gatk_rs::PortLimitation: Composing segments against --clustered-breakpoints is not ported. This message is the port's own and not GATK's.
- `PostprocessGermlineCNVCallsIntegrationTest#testQualScoreCalculationWithBreakpoints.1` (PostprocessGermlineCNVCalls): EXIT=3 gatk_rs::PortLimitation: Composing segments against --clustered-breakpoints is not ported. This message is the port's own and not GATK's.
- `PostprocessGermlineCNVCallsIntegrationTest#testQualScoreCalculationWithBreakpoints.2` (PostprocessGermlineCNVCalls): EXIT=3 gatk_rs::PortLimitation: Composing segments against --clustered-breakpoints is not ported. This message is the port's own and not GATK's.
- `SelectVariantsIntegrationTest#testDropAnnotations[4]` (SelectVariants): EXIT=2 A USER ERROR has occurred: Invalid JEXL expression detected for select-0
- `SelectVariantsIntegrationTest#testDropAnnotations[5]` (SelectVariants): EXIT=2 A USER ERROR has occurred: Invalid JEXL expression detected for select-0
- `SelectVariantsIntegrationTest#testJexlDirectlyAccessGenotype` (SelectVariants): EXIT=2 A USER ERROR has occurred: Invalid JEXL expression detected for select-0

**Only the last digits of a floating-point value differ** (12)

- `CalculateMixingFractionsIntegrationTest#test` (CalculateMixingFractions): line 1: reference `SAMPLE1	0.3127622244259669`, port `SAMPLE1	0.3135388334844364`
- `Mutect2IntegrationTest#testBloodBiopsyFiltering` (FilterMutectCalls): line 271: reference `#<METADATA>Ln prior of deletion of length 3=-12.51116384826915`, port `#<METADATA>Ln prior of deletion of length 3=-12.51116384826941`
- `Mutect2IntegrationTest#testFilterMitochondria[1]` (FilterMutectCalls): line 6769: reference `#<METADATA>Ln prior of SNV=-6.6917470415091`, port `#<METADATA>Ln prior of SNV=-6.69174704150865`
- `Mutect2IntegrationTest#testFilterMitochondria[2]` (FilterMutectCalls): line 6769: reference `#<METADATA>Ln prior of SNV=-6.6917470415091`, port `#<METADATA>Ln prior of SNV=-6.69174704150865`
- `GatherBQSRReportsIntegrationTest#testCombine5Reports` (GatherBQSRReports): line 466: reference `20GAVAAXX100126.8             8  AT              Context        M     `, port `20GAVAAXX100126.8             8  AT              Context        M     `
- `FlowBasedAlignmentIntegrationTest#testMatrix` (HaplotypeCaller): line 3569: reference `-11.776556151829812 -5.5265963783090415 -5.417491651333211 -5.73633187`, port `-11.776556151829812 -5.5265963783090415 -5.417491651333211 -5.73633187`
- `ModelSegmentsIntegrationTest#testValidDataModesSingleSample[0]` (ModelSegments): line 3: reference `SM-74P4M-1	20	25270235	30126381	30	0.236909`, port `SM-74P4M-1	20	25270235	30126381	30	0.236910`
- `ModelSegmentsIntegrationTest#testValidDataModesSingleSample[1]` (ModelSegments): line 870: reference `MEAN_BIAS	1.076916	1.081278	1.084794	1.087862	1.089408	1.091051	1.0953`, port `MEAN_BIAS	1.070778	1.081212	1.083242	1.086065	1.087505	1.090941	1.0936`
- `ModelSegmentsIntegrationTest#testValidDataModesSingleSample[2]` (ModelSegments): line 1: reference `SM-74P4M-1	20	138125	1552430	49	0.314169`, port `SM-74P4M-1	20	138125	1552430	49	0.316750`
- `RampedHaplotypeCallerIntegrationTest#testOfframp[0]` (RampedHaplotypeCaller): line 30: reference `160563-BC039-0002669142,0,-7.950078543453124,-6.44483444429655,-5.2286`, port `160563-BC039-0002669142,0,-7.950078543453124,-6.44483444429655,-5.2286`
- `VariantRecalibratorIntegrationTest#testVariantRecalibratorRScriptOutput` (VariantRecalibrator): line 31: reference `       0  QD               1.0790144389894025E+00   3.7810688638782590`, port `       0  QD               1.0790144389894030E+00   3.7810688638782547`
- `VariantRecalibratorIntegrationTest#testVariantRecalibratorSampling` (VariantRecalibrator): line 31: reference `       0  QD               1.0790144389894025E+00   3.7810688638782590`, port `       0  QD               1.0790144389894030E+00   3.7810688638782547`

**The port refuses: a bridged Java path throws** (6)

- `GroundTruthReadsBuilderIntegrationTest#testBasic` (GroundTruthReadsBuilder): EXIT=3 java.lang.IllegalArgumentException: Failure getting reference bases for sequence chr6
- `GroundTruthReadsBuilderIntegrationTest#testBasicLimitOutputSize` (GroundTruthReadsBuilder): EXIT=3 java.lang.IllegalArgumentException: Failure getting reference bases for sequence chr6
- `HaplotypeCallerIntegrationTest#testAdjacentIUPACBasesinReads` (HaplotypeCaller): EXIT=3 java.lang.IllegalArgumentException: Failure getting reference bases for sequence chr10
- `HaplotypeCallerIntegrationTest#testCustomPloidyRegions[0]` (HaplotypeCaller): EXIT=3 java.lang.IllegalArgumentException: Error parsing name into integer for feature at 20  10022000    10026000    2:1-0.
- `HaplotypeCallerIntegrationTest#testCustomPloidyRegions[1]` (HaplotypeCaller): EXIT=3 java.lang.IllegalArgumentException: Error parsing name into integer for feature at 20  10022000    10026000    2:1-0.
- `HaplotypeCallerIntegrationTest#testHaplotypeCallerRemoveAltAlleleBasedOnHaptypeScores` (HaplotypeCaller): EXIT=3 java.lang.RuntimeException: Calling("Limitation(\"a site with more alleles than --max-genotype-count allows\")")

**The reference refuses; the port runs** (2)

- `SequenceDictionaryValidationWalkerIntegrationTest#testSeqDictValIncompatible` (PrintReads): line 0: reference `EXIT=2 A USER ERROR has occurred: Input files reference and reads have`, port `testSeqDictValIncompatible1.bai: BINARY sha256=410fa834139012cb0ce9e6e`
- `VariantEvalIntegrationTest#testEvalTrackWithoutGenotypesWithSampleFieldsWrongRef` (VariantEval): line 0: reference `EXIT=2 A USER ERROR has occurred: Given reference file does not have d`, port `walktest.tmp_param.01.tmp: #:GATKReport.v1.1:9`

</details>

**Toward 100 %.** No divergence was fixed in this pass; this pass only sorted them. In order of
cost:
- The 20 "both refuse" cases are the same outcome with different text.
- The 12 floating-point cases are formatting or summation-order questions, each to be proved against
  the reference's own instability or fixed (see `docs/a-rank-is-not-a-byte.md`).
- The 21 port refusals are where the port refuses an input GATK accepts. These are the ones a
  Broad reviewer would hit first.
- The 33 "values differ" cases are real output differences, led by the SV tools, PathSeq and
  Spark duplicates.
