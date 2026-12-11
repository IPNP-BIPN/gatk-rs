# Benchmarks: the port against GATK 4.7.0.0 on chr20

Nightly run 48580465065 on `main` (4b9328f38), Linux x86-64 (AMD EPYC 9V74 80-Core Processor, 4 cores), 4 threads, 14g memory cap. Data: 1000 Genomes high coverage (NYGC), NA12878, 30x PCR-free 2x150, GRCh38_full_analysis_set_plus_decoy_hla, chr20.

Each cell is wall s / CPU s / peak RSS GiB. CPU and RSS ratios are port / GATK: below 1 the port is better. "Same output" is the byte comparison of every output file. The PR column names an open PR that changes the row; its numbers are not in this table until the PR is merged and the nightly reruns.

Totals: 64 tools at or under GATK in both CPU and RSS; 37 above it in CPU or RSS; 27 where only the port failed; 1 where only GATK failed; 20 where both failed (an argument problem in the harness); 15 not run.

## Above GATK in CPU or RSS

| Tool | GATK | Port | CPU ratio | RSS ratio | Same output | PR |
|---|---:|---:|---:|---:|:-:|---|
| AnnotateVcfWithExpectedAlleleFraction | 3.9 / 9.7 / 0.54 | 1.8 / 1.8 / 0.86 | 0.19 | 1.60 | yes |  |
| ApplyVQSR | 3.2 / 9.0 / 0.67 | 136.4 / 136.4 / 1.31 | 15.09 | 1.96 | yes | #1741 |
| ASEReadCounter | 77.2 / 82.9 / 0.69 | 93.6 / 99.0 / 0.16 | 1.19 | 0.24 | yes |  |
| BaseRecalibrator | 178.5 / 188.8 / 0.53 | 353.1 / 359.4 / 0.25 | 1.90 | 0.47 | yes |  |
| BaseRecalibratorSpark | 150.9 / 548.4 / 2.62 | 581.8 / 590.1 / 0.25 | 1.08 | 0.09 | yes |  |
| BuildBamIndex | 15.8 / 18.8 / 0.46 | 13.8 / 22.3 / 8.70 | 1.19 | 18.89 | yes |  |
| BwaMemIndexImageCreator | 81.2 / 82.8 / 0.48 | 25.2 / 25.1 / 4.43 | 0.30 | 9.23 | yes |  |
| CheckTerminatorBlock | 1.2 / 3.0 / 0.24 | 0.4 / 0.4 / 0.91 | 0.12 | 3.83 | yes |  |
| CollectBaseDistributionByCycleSpark | 13.5 / 46.3 / 1.28 | 30.2 / 34.5 / 11.59 | 0.75 | 9.05 | yes |  |
| Concordance | 3.7 / 9.0 / 0.44 | 1.7 / 1.8 / 0.74 | 0.20 | 1.68 | **no** |  |
| CountFalsePositives | 2.7 / 7.1 / 0.55 | 1.3 / 1.3 / 0.74 | 0.18 | 1.35 | yes |  |
| CountReads.cram | 45.0 / 53.5 / 1.02 | 62.5 / 108.3 / 0.16 | 2.02 | 0.16 | yes | noodles-cram (A7) |
| CountVariants | 9.2 / 13.7 / 0.43 | 1.8 / 2.4 / 0.72 | 0.17 | 1.68 | yes |  |
| CreateHadoopBamSplittingIndex | 8.1 / 10.3 / 0.47 | 7.5 / 7.5 / 1.05 | 0.73 | 2.22 | yes |  |
| ExtractOriginalAlignmentRecordsByNameSpark | 11.9 / 40.7 / 1.92 | 16.2 / 21.0 / 11.59 | 0.52 | 6.03 | **no** | #1765 |
| FilterVariantTranches | 4.6 / 12.1 / 0.72 | 179.7 / 179.7 / 0.95 | 14.83 | 1.31 | yes | #1741 |
| FixVcfHeader | 25.6 / 32.4 / 0.44 | 34.9 / 34.7 / 8.69 | 1.07 | 19.65 | **no** | #1572 |
| FlagStatSpark | 13.9 / 47.7 / 1.64 | 18.6 / 22.7 / 11.59 | 0.48 | 7.07 | yes |  |
| GatherBamFiles | 1.9 / 3.6 / 0.24 | 1.7 / 1.7 / 2.72 | 0.47 | 11.11 | yes |  |
| GnarlyGenotyper | 3.0 / 7.7 / 0.51 | 2.6 / 2.7 / 1.70 | 0.35 | 3.31 | yes | #1752 |
| HaplotypeCallerSpark | 2479.2 / 7651.0 / 2.69 | 5367.7 / 5345.0 / 9.47 | 0.70 | 3.52 | **no** |  |
| IndexFeatureFile | 9.3 / 13.5 / 0.57 | 3.9 / 4.5 / 1.36 | 0.33 | 2.39 | **no** |  |
| LeftAlignAndTrimVariants | 19.9 / 27.4 / 0.58 | 33.6 / 32.2 / 9.57 | 1.17 | 16.47 | yes | #1573 |
| MakeSitesOnlyVcf | 10.5 / 16.2 / 0.31 | 15.8 / 16.0 / 5.46 | 0.99 | 17.63 | yes | #1571 |
| MergeVcfs | 26.6 / 33.4 / 0.34 | 58.0 / 57.3 / 13.50 | 1.71 | 39.92 | yes | #1571 |
| PathSeqBuildKmers | 17.5 / 20.3 / 2.00 | 14.5 / 14.5 / 2.03 | 0.71 | 1.01 | yes |  |
| PrintReads.cram | 78.9 / 112.4 / 0.95 | 158.6 / 249.4 / 13.12 | 2.22 | 13.83 | yes |  |
| PrintVariantsSpark | 418.1 / 458.9 / 1.78 | 15.0 / 15.2 / 8.68 | 0.03 | 4.88 | yes |  |
| ReblockGVCF | 47.0 / 57.3 / 0.62 | 54.0 / 50.2 / 13.39 | 0.88 | 21.67 | **no** | #1751 |
| RenameSampleInVcf | 2.9 / 7.2 / 0.38 | 1.2 / 1.3 / 0.68 | 0.18 | 1.77 | yes |  |
| SortVcf | 43.1 / 73.5 / 3.34 | 28.9 / 29.4 / 5.57 | 0.40 | 1.67 | **no** |  |
| SplitCRAM | 2.2 / 5.6 / 0.47 | 8.8 / 8.6 / 4.55 | 1.53 | 9.65 | **no** |  |
| UpdateVcfSequenceDictionary | 17.7 / 23.9 / 0.37 | 12.1 / 12.4 / 4.65 | 0.52 | 12.40 | yes | #1571 |
| ValidateVariants | 10.3 / 15.1 / 0.68 | 15.6 / 15.9 / 4.78 | 1.06 | 7.06 | yes | #1573 |
| VariantEval | 14.5 / 22.0 / 0.54 | 15.3 / 15.6 / 3.19 | 0.71 | 5.97 | yes | #1753 |
| VariantFiltration | 3.1 / 8.0 / 0.53 | 2.9 / 2.9 / 1.73 | 0.37 | 3.27 | yes | #1754, #1757 |
| VcfFormatConverter | 18.3 / 24.5 / 0.41 | 12.2 / 12.5 / 4.65 | 0.51 | 11.31 | yes | #1572 |

## Only the port failed

| Tool | GATK | Port | PR |
|---|---:|---|---|
| AddOriginalAlignmentTags | 42.5 / 78.2 / 0.55 | out of memory after 17 s, 13.98 GiB |  |
| ApplyBQSR | 162.2 / 243.5 / 0.46 | out of memory after 44 s, 13.98 GiB |  |
| ApplyBQSRSpark | 200.8 / 719.5 / 3.91 | out of memory after 71 s, 13.97 GiB |  |
| BQSRPipelineSpark | 426.2 / 1553.6 / 4.01 | out of memory after 688 s, 13.97 GiB |  |
| CalcMetadataSpark | 14.1 / 48.6 / 1.43 | exit 2 after 4 s, 0.02 GiB |  |
| CalculateGenotypePosteriors | 12.9 / 21.0 / 0.91 | timed out after 1801 s, 9.21 GiB | #1743 |
| CombineGVCFs | 51.0 / 63.8 / 0.73 | out of memory after 25 s, 13.98 GiB | #1751 |
| CompareDuplicatesSpark | 131.2 / 501.1 / 3.99 | out of memory after 30 s, 13.98 GiB |  |
| DepthOfCoverage | 591.8 / 601.1 / 0.51 | exit 3 after 0 s, 0.02 GiB |  |
| EvaluateInfoFieldConcordance | 3.0 / 7.3 / 0.55 | exit 2 after 0 s, 0.02 GiB |  |
| FilterAlignmentArtifacts | 2633.0 / 2662.7 / 0.90 | exit 3 after 23 s, 13.68 GiB |  |
| FlagStat.cram | 45.4 / 54.4 / 1.02 | out of memory after 133 s, 13.98 GiB |  |
| GenomicsDBImport | 89.9 / 92.4 / 0.39 | out of memory after 29 s, 13.98 GiB |  |
| GenotypeGVCFs | 42.9 / 55.2 / 0.70 | out of memory after 16 s, 13.98 GiB |  |
| HaplotypeCaller | 8829.5 / 8939.1 / 1.67 | out of memory after 587 s, 13.98 GiB | #1738 |
| MarkDuplicates | 76.0 / 124.9 / 3.79 | exit 2 after 0 s, 0.01 GiB |  |
| MeanQualityByCycleSpark | 14.4 / 42.7 / 1.56 | out of memory after 21 s, 13.98 GiB |  |
| Mutect2 | 6058.0 / 6101.2 / 0.95 | out of memory after 22 s, 13.99 GiB | #1738, #1739 |
| PathSeqFilterSpark | 283.4 / 1083.7 / 2.69 | out of memory after 18 s, 13.97 GiB |  |
| PrintFileDiagnostics | 2.5 / 6.8 / 0.25 | exit 3 after 0 s, 0.30 GiB |  |
| QualityScoreDistributionSpark | 14.9 / 46.6 / 1.63 | out of memory after 22 s, 13.98 GiB |  |
| ReadsPipelineSpark | 3367.7 / 10011.9 / 4.22 | out of memory after 36 s, 13.98 GiB |  |
| ReferenceBlockConcordance | 23.3 / 28.7 / 0.69 | out of memory after 38 s, 13.98 GiB |  |
| RevertSamSpark | 35.9 / 97.6 / 1.26 | out of memory after 22 s, 13.98 GiB |  |
| SortSamSpark | 77.9 / 254.3 / 3.92 | out of memory after 31 s, 13.98 GiB |  |
| UnmarkDuplicates | 18.7 / 35.9 / 0.47 | out of memory after 28 s, 13.98 GiB |  |
| VariantRecalibrator | 14.0 / 22.7 / 1.10 | exit 2 after 1 s, 0.05 GiB |  |

## At or under GATK in CPU and RSS

| Tool | GATK | Port | CPU ratio | RSS ratio | Same output | PR |
|---|---:|---:|---:|---:|:-:|---|
| AnalyzeCovariates | 1.7 / 4.5 / 0.25 | 0.1 / 0.1 / 0.03 | 0.02 | 0.10 | yes |  |
| AnnotateIntervals | 2.8 / 7.8 / 0.45 | 0.5 / 0.5 / 0.02 | 0.06 | 0.05 | yes |  |
| AnnotateVcfWithBamDepth | 305.0 / 312.1 / 0.71 | 7.7 / 12.3 / 0.63 | 0.04 | 0.89 | yes |  |
| CalculateContamination | 3.2 / 6.3 / 0.46 | 1.4 / 1.4 / 0.04 | 0.22 | 0.08 | yes |  |
| CalculateMixingFractions | 210.8 / 218.4 / 0.68 | 8.2 / 13.0 / 0.38 | 0.06 | 0.55 | yes |  |
| CalibrateDragstrModel | 20.0 / 27.0 / 0.50 | 7.8 / 12.7 / 0.06 | 0.47 | 0.12 | yes | #1766 |
| CallableLoci | 91.3 / 97.0 / 0.49 | 88.0 / 93.3 / 0.12 | 0.96 | 0.24 | yes |  |
| CallCopyRatioSegments | 1.6 / 4.1 / 0.25 | 0.0 / 0.0 / 0.02 | 0.00 | 0.08 | yes |  |
| CheckReferenceCompatibility | 1.7 / 4.1 / 0.25 | 0.1 / 0.1 / 0.02 | 0.02 | 0.08 | yes |  |
| ClipReads | 26.8 / 53.6 / 0.59 | 21.1 / 50.6 / 0.04 | 0.94 | 0.07 | yes |  |
| CollectAllelicCounts | 25.0 / 32.3 / 1.13 | 21.0 / 25.1 / 0.10 | 0.78 | 0.09 | yes | #1744 |
| CollectAllelicCountsSpark | 103.8 / 382.9 / 4.07 | 29.1 / 33.3 / 0.11 | 0.09 | 0.03 | yes |  |
| CollectF1R2Counts | 263.0 / 270.1 / 0.67 | 186.9 / 192.5 / 0.06 | 0.71 | 0.08 | yes |  |
| CollectInsertSizeMetricsSpark | 15.5 / 53.1 / 1.54 | 14.8 / 19.9 / 0.03 | 0.37 | 0.02 | yes |  |
| CollectReadCounts | 32.1 / 40.3 / 0.57 | 10.1 / 16.4 / 0.04 | 0.41 | 0.06 | yes |  |
| CompareBaseQualities | 52.0 / 55.3 / 0.39 | 11.9 / 28.2 / 0.04 | 0.51 | 0.10 | **no** |  |
| CompareIntervalLists | 2.3 / 6.4 / 0.45 | 0.1 / 0.1 / 0.02 | 0.01 | 0.04 | yes |  |
| ComposeSTRTableFile | 7.0 / 9.6 / 0.42 | 3.6 / 3.6 / 0.08 | 0.37 | 0.19 | yes |  |
| CountBases | 17.8 / 21.2 / 0.44 | 5.3 / 9.8 / 0.03 | 0.46 | 0.07 | yes |  |
| CountBasesInReference | 6.2 / 8.4 / 0.43 | 2.0 / 2.0 / 0.02 | 0.23 | 0.04 | yes |  |
| CountBasesSpark | 13.4 / 45.7 / 1.60 | 10.2 / 15.2 / 0.03 | 0.33 | 0.02 | yes |  |
| CountReads | 17.9 / 21.5 / 0.44 | 6.0 / 10.6 / 0.03 | 0.49 | 0.07 | yes |  |
| CountReadsSpark | 9.6 / 32.3 / 1.57 | 9.8 / 14.6 / 0.03 | 0.45 | 0.02 | yes |  |
| CountVariantsSpark | 10.0 / 24.0 / 0.79 | 1.9 / 2.4 / 0.72 | 0.10 | 0.91 | yes |  |
| DenoiseReadCounts | 3.0 / 8.2 / 0.29 | 0.1 / 0.1 / 0.03 | 0.01 | 0.11 | yes |  |
| DumpTabixIndex | 1.9 / 5.0 / 0.24 | 0.0 / 0.0 / 0.02 | 0.00 | 0.06 | yes |  |
| FastaAlternateReferenceMaker | 11.7 / 17.2 / 0.91 | 6.8 / 6.9 / 0.47 | 0.40 | 0.51 | yes | #1742 |
| FastaReferenceMaker | 8.1 / 11.1 / 0.80 | 2.4 / 2.4 / 0.14 | 0.21 | 0.17 | yes |  |
| FilterIntervals | 2.8 / 7.6 / 0.41 | 0.1 / 0.1 / 0.04 | 0.01 | 0.09 | yes |  |
| FilterMutectCalls | 18.0 / 29.7 / 0.80 | 9.7 / 9.7 / 0.60 | 0.33 | 0.75 | yes |  |
| FilterVcf | 3.7 / 10.1 / 0.35 | 1.2 / 1.2 / 0.14 | 0.12 | 0.41 | yes |  |
| FlagStat | 18.6 / 22.0 / 0.44 | 5.4 / 9.9 / 0.03 | 0.45 | 0.07 | yes |  |
| GatherBQSRReports | 2.7 / 6.9 / 0.41 | 0.9 / 0.9 / 0.03 | 0.14 | 0.07 | yes |  |
| GatherPileupSummaries | 1.5 / 3.9 / 0.25 | 0.1 / 0.1 / 0.04 | 0.02 | 0.14 | yes |  |
| GatherVcfs | 2.0 / 5.2 / 0.25 | 0.1 / 0.1 / 0.02 | 0.01 | 0.08 | yes |  |
| GatherVcfsCloud | 2.1 / 5.4 / 0.25 | 0.0 / 0.0 / 0.02 | 0.01 | 0.06 | yes |  |
| GetPileupSummaries | 26.0 / 33.7 / 1.12 | 23.7 / 27.8 / 0.24 | 0.83 | 0.21 | yes |  |
| GetSampleName | 1.6 / 4.0 / 0.25 | 0.0 / 0.0 / 0.02 | 0.00 | 0.09 | yes |  |
| LearnReadOrientationModel | 8.6 / 13.3 / 0.50 | 3.6 / 3.6 / 0.04 | 0.27 | 0.08 | **no** |  |
| LeftAlignIndels | 23.9 / 50.1 / 0.67 | 21.8 / 48.0 / 0.04 | 0.96 | 0.06 | yes |  |
| MergeAnnotatedRegions | 1.7 / 4.4 / 0.29 | 0.0 / 0.0 / 0.02 | 0.00 | 0.07 | yes |  |
| MergeAnnotatedRegionsByAnnotation | 1.7 / 4.5 / 0.26 | 0.0 / 0.0 / 0.02 | 0.00 | 0.07 | yes |  |
| MergeMutectStats | 1.7 / 4.1 / 0.23 | 0.0 / 0.0 / 0.02 | 0.00 | 0.07 | yes |  |
| ModelSegments | 12.3 / 24.4 / 0.58 | 3.3 / 3.3 / 0.14 | 0.14 | 0.24 | yes |  |
| Pileup | 42.6 / 47.7 / 0.51 | 22.4 / 23.6 / 0.08 | 0.49 | 0.16 | yes |  |
| PileupSpark | 31.9 / 109.2 / 2.79 | 24.6 / 25.7 / 0.12 | 0.24 | 0.04 | **no** |  |
| PreprocessIntervals | 2.3 / 5.6 / 0.38 | 0.1 / 0.1 / 0.14 | 0.03 | 0.38 | yes |  |
| PrintBGZFBlockInformation | 2.1 / 5.3 / 0.37 | 0.1 / 0.1 / 0.07 | 0.01 | 0.20 | yes |  |
| PrintDistantMates | 24.4 / 35.3 / 2.04 | 9.3 / 15.6 / 1.54 | 0.44 | 0.75 | yes |  |
| PrintReads | 22.9 / 47.3 / 0.60 | 14.4 / 44.4 / 0.04 | 0.94 | 0.07 | yes |  |
| PrintReadsHeader | 1.5 / 4.0 / 0.26 | 0.0 / 0.0 / 0.02 | 0.00 | 0.09 | yes |  |
| ReadAnonymizer | 163.3 / 255.6 / 3.22 | 60.3 / 84.4 / 0.04 | 0.33 | 0.01 | **no** |  |
| RemoveNearbyIndels | 19.1 / 25.9 / 0.58 | 10.2 / 10.2 / 0.02 | 0.39 | 0.04 | yes |  |
| SelectVariants | 2.6 / 7.1 / 0.52 | 0.9 / 0.9 / 0.02 | 0.12 | 0.05 | yes |  |
| SelectVariants.gnomad | 17.8 / 24.7 / 0.67 | 15.0 / 15.0 / 0.02 | 0.61 | 0.04 | yes |  |
| ShiftFasta | 1.8 / 4.3 / 0.43 | 0.3 / 0.3 / 0.14 | 0.06 | 0.32 | yes |  |
| SplitIntervals | 1.4 / 3.6 / 0.26 | 0.0 / 0.0 / 0.02 | 0.00 | 0.06 | yes |  |
| SplitReads | 28.5 / 50.7 / 0.75 | 21.3 / 47.6 / 0.04 | 0.94 | 0.06 | yes |  |
| SplitVcfs | 17.9 / 23.7 / 0.37 | 11.2 / 11.2 / 0.14 | 0.47 | 0.38 | **no** |  |
| TagGermlineEvents | 1.8 / 4.9 / 0.32 | 0.0 / 0.0 / 0.02 | 0.00 | 0.07 | yes |  |
| UpdateVCFSequenceDictionary | 18.5 / 25.2 / 0.66 | 9.6 / 9.6 / 0.02 | 0.38 | 0.03 | yes |  |
| VariantAnnotator | 610.7 / 622.0 / 0.84 | 281.8 / 411.5 / 0.76 | 0.66 | 0.91 | yes |  |
| VariantsToTable | 21.9 / 27.0 / 0.51 | 6.4 / 6.4 / 0.02 | 0.24 | 0.04 | yes |  |
| VcfToIntervalList | 11.4 / 16.6 / 0.38 | 5.5 / 5.5 / 0.02 | 0.33 | 0.05 | yes |  |

## Only GATK failed

| Tool | GATK | Port | PR |
|---|---|---:|---|
| LocalAssembler | exit 1 | 39.3 / 39.4 / 0.91 | #1758 |

## Both failed

| Tool | GATK | Port | PR |
|---|---|---|---|
| AddCommentsToBam | exit 3 | exit 3 |  |
| AlleleFrequencyQC | exit 3 | exit 2 |  |
| BwaAndMarkDuplicatesPipelineSpark | exit 3 | exit 3 |  |
| BwaSpark | exit 3 | exit 3 |  |
| CollectMultipleMetricsSpark | exit 52 | out of memory |  |
| CollectSVEvidence | exit 1 | exit 1 |  |
| CombineSegmentBreakpoints | exit 1 | exit 1 |  |
| CompareReferences | exit 3 | exit 3 |  |
| ConvertCountsToDepthFile | exit 2 | exit 2 |  |
| CRAMIssue8768Detector | exit 1 | exit 1 | #1764 |
| ExtractSVEvidenceSpark | exit 1 | exit 1 |  |
| ExtractVariantAnnotations | exit 1 | exit 1 |  |
| FindBadGenomicKmersSpark | timed out | timed out |  |
| GatherTranches | exit 2 | exit 2 |  |
| PrintReadCounts | exit 2 | exit 2 |  |
| RevertBaseQualityScores | exit 2 | exit 2 |  |
| SetNmAndUqTags | exit 3 | out of memory |  |
| SetNmMdAndUqTags | exit 3 | out of memory |  |
| ValidateBasicSomaticShortMutations | exit 1 | exit 1 |  |
| VCFComparator | exit 3 | exit 2 |  |

## Not run

| Tool | Why |
|---|---|
| BaseRecalibrator.cram | timer failed: Killed |
| CollectQualityYieldMetricsSpark | timer failed: Killed |
| CondenseDepthEvidence | no reference output from CollectSVEvidence to run on |
| DiscoverVariantsFromContigAlignmentsSAMSpark | no reference output from FindBreakpointEvidenceSpark to run on |
| ExampleMultiFeatureWalker | no reference output from CollectSVEvidence to run on |
| FindBreakpointEvidenceSpark | no reference output from FindBadGenomicKmersSpark to run on |
| MarkDuplicatesSpark | timer failed: Killed |
| PrintReadsSpark | timer failed: Killed |
| PrintSVEvidence | no reference output from CollectSVEvidence to run on |
| ScoreVariantAnnotations | no reference output from TrainVariantAnnotationsModel to run on |
| SiteDepthtoBAF | no reference output from CollectSVEvidence to run on |
| StructuralVariantDiscoverer | no reference output from FindBreakpointEvidenceSpark to run on |
| StructuralVariationDiscoveryPipelineSpark | no reference output from FindBadGenomicKmersSpark to run on |
| SvDiscoverFromLocalAssemblyContigAlignmentsSpark | no reference output from FindBreakpointEvidenceSpark to run on |
| TrainVariantAnnotationsModel | no reference output from ExtractVariantAnnotations to run on |
