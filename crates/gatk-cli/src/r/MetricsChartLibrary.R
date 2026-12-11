#NOTE: the port sources this after RPlotBootstrap.R, ahead of a metrics chart script.
#What GATK's metrics chart scripts share, on ggplot2.

#The histogram of a metrics file: the table two lines past its second blank line, past the blank
#and the "## HISTOGRAM" line, as the reference's scan for blank lines finds it.
ReadMetricsHistogram = function(metrics_file, check.names=TRUE) {
    blank = which(readLines(metrics_file) == "")
    return(read.table(metrics_file, header=TRUE, sep="\t", skip=blank[2] + 1, comment.char="", quote="",
                      check.names=check.names, stringsAsFactors=FALSE))
}

#"<what>\nin file <bam> (<subtitle>)", the reference's title, with its space before an empty subtitle.
ChartTitle = function(what, bam_file, subtitle) {
    return(paste(what, "\nin file ", bam_file, " ", ifelse(subtitle == "", "", paste("(", subtitle, ")", sep="")), sep=""))
}

#R's type="h": a vertical line from nought to each value.
Spikes = function(frame, x, y, width=0.5, ...) {
    return(geom_segment(data=frame, aes(x=.data[[x]], xend=.data[[x]], y=0, yend=.data[[y]], colour=SERIES),
                        linewidth=width, na.rm=TRUE, ...))
}

#A page per figure, 7 inches square as pdf() opens by default.
WritePdf = function(output_file, figures, width=7, height=7) {
    pdf(output_file, width=width, height=height)
    for (figure in figures) {
        print(figure)
    }
    invisible(dev.off())
}

#The legend inside the panel at a corner, as legend("topleft") and legend("topright") put it.
LegendAt = function(corner) {
    return(theme(legend.position="inside", legend.position.inside=corner, legend.justification=corner,
                 legend.title=element_blank(), legend.background=element_rect(colour="black", linewidth=0.3)))
}
