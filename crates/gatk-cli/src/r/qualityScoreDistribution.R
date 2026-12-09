#NOTE: the port first sources RPlotBootstrap.R and MetricsChartLibrary.R
#GATK's qualityScoreDistribution.R on ggplot2: the count of each quality as a wide spike, and the
#count of each original quality, where the file has it, a quarter to its right.
RequirePackages(c("ggplot2", "cowplot"))

library(ggplot2)

args = commandArgs(TRUE)
metrics_file = args[1]
output_file = args[2]
bam_file = args[3]
subtitle = ifelse(length(args) < 4, "", args[4])

histogram = ReadMetricsHistogram(metrics_file)
colors = c("Quality Scores"="blue", "Original Quality Scores"="lightcyan2")
#lwd=5 in the reference: ggplot2's linewidth is in .pt units of lwd.
width = 5 / .pt
figure = ggplot()
if (!is.null(histogram[["COUNT_OF_OQ"]])) {
    original = data.frame(QUALITY=histogram[["QUALITY"]] + 0.25, VALUE=histogram[["COUNT_OF_OQ"]], SERIES="Original Quality Scores")
    figure = figure + Spikes(original, "QUALITY", "VALUE", width=width, lineend="square")
}
quality = data.frame(QUALITY=histogram[["QUALITY"]], VALUE=histogram[["COUNT_OF_Q"]], SERIES="Quality Scores")
figure = figure + Spikes(quality, "QUALITY", "VALUE", width=width, lineend="square") +
    scale_colour_manual(values=colors, limits=names(colors)) +
    labs(title=ChartTitle("Quality Score Distribution", bam_file, subtitle), x="Quality Score", y="Observations") +
    GatkPlotTheme() + LegendAt(c(0, 1))
WritePdf(output_file, list(figure))
