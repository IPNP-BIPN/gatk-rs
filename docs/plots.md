# Plots: R, optional

The plots stay in R, as in GATK, and R is an optional dependency. The scripts are gatk-rs's own
rewrites on ggplot2, with cowplot for figures of several panels, under `crates/gatk-cli/src/r/`:
PlotDenoisedCopyRatios, PlotModeledSegments, AlleleFrequencyQC, the `--chart` of
MeanQualityByCycleSpark and QualityScoreDistributionSpark, CollectInsertSizeMetricsSpark's
`--produce-plot` and AnalyzeCovariates' `--plots-report-file`.
They are embedded in the binary and run the way GATK's `RScriptExecutor` runs its own. They load
**ggplot2 and cowplot and nothing else**; GATK's gsalib, gplots, reshape, optparse and data.table are
not needed.

```bash
Rscript -e 'install.packages(c("ggplot2", "cowplot"))'
```

`packaging/Dockerfile` installs R and both packages from Debian.

## When R cannot draw

Every script first sources `RPlotBootstrap.R`, which checks that both packages load. A missing
package is installed, with what it needs, into the user's library (`R_LIBS_USER`, created if
absent, never the system library), from the Posit Package Manager snapshot of the date
`R_PACKAGE_SNAPSHOT` names, so every machine gets the same versions; on Linux it takes the
distribution's binaries when the manager has them. One line on stderr names the package, its
version and the library. `GATK_RS_NO_R_INSTALL=1` (or `PICARD_RS_NO_R_INSTALL=1`; the bootstrap
is shared with picard-rs) turns the install off, for offline and locked-down hosts.

A package still missing after that (no `R_LIBS_USER`, no network, no compiler, or the opt-out)
is named on stderr with the line that installs it, and the script ends with status 64.

What the tool then does depends on whether the plot is its output:

| tool | the plot is | no `Rscript`, or a package missing |
|---|---|---|
| PlotDenoisedCopyRatios, PlotModeledSegments | the output | the run fails: GATK's "Unable to execute Rscript command" (or the package message), then the install line |
| AlleleFrequencyQC | beside the metrics | the metrics are written, a `WARN` names what is missing, and the run succeeds |
| MeanQualityByCycleSpark, QualityScoreDistributionSpark `--chart`; CollectInsertSizeMetricsSpark `--produce-plot` | beside the metrics | the same |
| AnalyzeCovariates `--plots-report-file` | the output without `--intermediate-csv-file`, beside the csv with it | fails without the csv; writes the csv and warns with it |

Any other failure of a script is GATK's `RScriptExecutorException`, whatever the tool.

Where the plot is beside another output, this differs from GATK, which fails the run after writing
that output.

CollectBaseDistributionByCycleSpark takes `--chart` and draws nothing, as GATK: its metrics file has
no histogram, and GATK only draws when it has one.

## The metric charts

GATK's metrics chart scripts drew with base graphics, and BQSR.R loaded gsalib, gplots and reshape.
The rewrites keep each chart's data series, axes, titles and file type:

- **meanQualityByCycle.R**: the mean quality of each cycle as spikes, the mean original quality
  as a line, the quality axis from 0 to 50, one PDF page.
- **qualityScoreDistribution.R**: the count of each quality as spikes, the original qualities a
  quarter to their right, one page.
- **insertSizeHistogram.R**: a page per accumulation level, FR, RF and TANDEM as spikes, the width
  given by `--width` or the largest insert size. GATK's copy draws nothing at all when a level has
  pairs in two orientations; Picard's copy fixed that, and the rewrite follows Picard.
- **BQSR.R**: GATK's five pages at 15 by 9 inches: the arguments, the accuracy graphs, the
  observation and mean-quality graphs, the overall error rates and the per-quality table. gsalib's
  report reader is a short base R function here, and gplots' `textplot` a ggplot2 table. GATK draws
  a random 2,000 points per event type; the rewrite draws the same number from a fixed seed, so two
  runs give the same PDF.

## How it is checked

No pixel is compared: cairo's rasterisation and the fonts differ between machines.

- **What R is fed and what it plots.** Each script exports the data frames it drew as `.data.rds`.
  `crates/gatk-cli/tests/r_plots_end_to_end.rs` reads them back and compares them with what GATK's
  own scripts handed their graphics calls (`tools/readfilter-conformance/RPlotsTrace.R`). It also
  compares the side files byte for byte, the PNGs' pixel size and resolution, the status of every
  run and the files each run leaves.
- **The arguments the script gets.** `interpreter_tools_end_to_end.rs` puts a fake `Rscript` on
  `PATH` and checks the command line, the executor's exception and the missing-package refusal. It
  needs no R.
- **Without R.** The R suite runs AlleleFrequencyQC and PlotDenoisedCopyRatios again with an empty
  `PATH`, and checks the skip and the refusal described above.
- **The install decision.** The same suite runs `MissingPackages` with stand-ins for "installed"
  and "install": present, missing and installed, missing with the opt-out, and a failed install.
  No package is downloaded in CI.
- **The metric charts.** `metric_charts_end_to_end.rs` runs each chart through the port, on a
  fake `Rscript` that records its arguments and the files it is handed, and checks that the
  metrics file the script reads is the one the tool wrote. Where R is installed it runs the real
  scripts and checks that each PDF is a PDF with its number of pages.
- **R in CI.** The `oracle-with-r` job installs only `r-base-core`, `r-cran-ggplot2` and
  `r-cran-cowplot`, which proves that the scripts need nothing else, and runs both suites with
  `GATK_RS_REQUIRE_R=1`.
