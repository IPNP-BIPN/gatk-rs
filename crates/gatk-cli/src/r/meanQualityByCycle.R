#NOTE: the port first sources RPlotBootstrap.R and MetricsChartLibrary.R
#GATK's meanQualityByCycle.R on ggplot2: the mean quality of each cycle as spikes, and the mean
#original quality, where the file has it, as a line; the quality axis from 0 to 50.
RequirePackages(c("ggplot2", "cowplot"))

library(ggplot2)

args = commandArgs(TRUE)
metrics_file = args[1]
output_file = args[2]
bam_file = args[3]
subtitle = ifelse(length(args) < 4, "", args[4])

histogram = ReadMetricsHistogram(metrics_file)
colors = c("Mean Quality"="darkblue", "Mean Original Quality"=rgb(1, 0.25, 0.25, 0.75))
quality = data.frame(CYCLE=histogram[["CYCLE"]], VALUE=histogram[["MEAN_QUALITY"]], SERIES="Mean Quality")
figure = ggplot() + Spikes(quality, "CYCLE", "VALUE")
if (!is.null(histogram[["MEAN_ORIGINAL_QUALITY"]])) {
    original = data.frame(CYCLE=histogram[["CYCLE"]], VALUE=histogram[["MEAN_ORIGINAL_QUALITY"]], SERIES="Mean Original Quality")
    figure = figure + geom_line(data=original, aes(x=CYCLE, y=VALUE, colour=SERIES), na.rm=TRUE)
}
figure = figure +
    scale_colour_manual(values=colors, limits=names(colors)) +
    coord_cartesian(ylim=c(0, 50)) +
    labs(title=ChartTitle("Quality by Cycle", bam_file, subtitle), x="Cycle", y="Mean Quality") +
    GatkPlotTheme() + LegendAt(c(0, 1))
WritePdf(output_file, list(figure))
