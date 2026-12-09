# Plots: R, optional

The plots stay in R, as in GATK, and R is an optional dependency. The scripts are gatk-rs's own
rewrites on ggplot2, with cowplot for figures of several panels, under `crates/gatk-cli/src/r/`.
They are embedded in the binary and run the way GATK's `RScriptExecutor` runs its own. They load
**ggplot2 and cowplot and nothing else**; GATK's gsalib, gplots, reshape, optparse and data.table are
not needed.

```bash
Rscript -e 'install.packages(c("ggplot2", "cowplot"))'
```

`packaging/Dockerfile` installs R and both packages from Debian.

## When R cannot draw

Every script first sources `RPlotBootstrap.R`, which checks that both packages load. A missing
package is named on stderr with the line that installs it, and the script ends with status 64.
Nothing is installed at run time.

What the tool then does depends on whether the plot is its output:

| tool | the plot is | no `Rscript`, or a package missing |
|---|---|---|
| PlotDenoisedCopyRatios, PlotModeledSegments | the output | the run fails: GATK's "Unable to execute Rscript command" (or the package message), then the install line |
| AlleleFrequencyQC | beside the metrics | the metrics are written, a `WARN` names what is missing, and the run succeeds |

Any other failure of a script is GATK's `RScriptExecutorException`, whatever the tool.

AlleleFrequencyQC differs from GATK here: GATK fails the run after writing the metrics.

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
- **R in CI.** The `oracle-with-r` job installs only `r-base-core`, `r-cran-ggplot2` and
  `r-cran-cowplot`, which proves that the scripts need nothing else, and runs both suites with
  `GATK_RS_REQUIRE_R=1`.
