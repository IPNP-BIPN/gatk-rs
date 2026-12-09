#NOTE: the port first sources RPlotBootstrap.R and MetricsChartLibrary.R
#GATK's insertSizeHistogram.R on ggplot2: a page per level of the histogram (all reads, a sample,
#a library, a read group), with the FR, RF and TANDEM counts each as spikes.
RequirePackages(c("ggplot2", "cowplot"))

library(ggplot2)

args = commandArgs(TRUE)
metrics_file = args[1]
pdf_file = args[2]
bam_name = args[3]
histogram_width = ifelse(length(args) < 4, 0, as.numeric(args[4]))

histogram = ReadMetricsHistogram(metrics_file, check.names=FALSE)

#Each column is "<level>.<orientation>_count". GATK's copy strips the orientation before it looks
#for duplicated names, so a level with pairs in two orientations stops it drawing anything. Picard's
#own copy has since drawn those as one page per level, and so does this; what is left to refuse is
#two columns of one name, two levels named alike.
if (any(duplicated(names(histogram)))) {
    print(paste("Not creating insert size PDF as there are duplicated header names:", names(histogram)[which(duplicated(names(histogram)))]))
    quit(save="no", status=0, runLast=FALSE)
}
levels = unique(sub("\\.(fr|rf|tandem)_count$", "", names(histogram)[-1]))
colors = c("FR"="red", "RF"="blue", "TANDEM"="orange")

pages = lapply(levels, function(level) {
    series = list()
    for (orientation in names(colors)) {
        column = paste(level, paste(tolower(orientation), "count", sep="_"), sep=".")
        if (column %in% names(histogram)) {
            series[[length(series) + 1]] = data.frame(INSERT_SIZE=histogram[["insert_size"]], COUNT=histogram[[column]], SERIES=orientation)
        }
    }
    frame = do.call(rbind, series)
    x_max = ifelse(histogram_width > 0, histogram_width, max(histogram[["insert_size"]]))
    return(ggplot() + Spikes(frame, "INSERT_SIZE", "COUNT") +
        scale_colour_manual(values=colors, limits=unique(frame[["SERIES"]])) +
        coord_cartesian(xlim=c(0, x_max), ylim=c(0, max(frame[["COUNT"]]))) +
        labs(title=paste("Insert Size Histogram for", level, "\nin file", bam_name), x="Insert Size", y="Count") +
        GatkPlotTheme() + LegendAt(c(1, 1)))
})
WritePdf(pdf_file, pages)
