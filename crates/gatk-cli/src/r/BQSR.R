#NOTE: the port first sources RPlotBootstrap.R
#GATK's BQSR.R on ggplot2 and cowplot, without gsalib, gplots or reshape: the same five pages of a
#15 by 9 inch PDF. 1, the arguments; 2, the empirical against the reported quality, and the
#accuracy by cycle and by context; 3, the observations by quality and the mean quality by cycle and
#by context; 4, the overall error rates by event type; 5, the error rates by quality score.
RequirePackages(c("ggplot2", "cowplot"))

library(ggplot2)

args = commandArgs(TRUE)
csv_file = args[1]
report_file = args[2]
pdf_file = args[3]

#gsalib's gsa.read.gatkreport for a GATKReport v1.x: each table is a "#:GATKTable:<name>:..." line
#and its whitespace-separated rows up to the next blank line, named by that line.
ReadGatkReport = function(report_file) {
    lines = readLines(report_file)
    tables = list()
    starts = grep("^#:GATKTable:[^:]+:[^:]*$", lines)
    for (start in starts) {
        name = strsplit(lines[start], ":", fixed=TRUE)[[1]][3]
        rows = lines[(start + 1):length(lines)]
        rows = rows[seq_len(match(TRUE, c(rows == "" | startsWith(rows, "#:"), TRUE)) - 1)]
        table = read.table(text=rows, header=TRUE, sep="", quote="", comment.char="", colClasses="character",
                           check.names=FALSE, stringsAsFactors=FALSE)
        table[] = lapply(table, type.convert, as.is=TRUE)
        tables[[name]] = table
    }
    return(tables)
}

data = read.csv(csv_file, stringsAsFactors=TRUE)

data$Recalibration = as.factor(sapply(as.character(data$Recalibration), function(x) {
    xu = toupper(x)
    if (xu == "ORIGINAL") "BEFORE" else
        if (xu == "RECALIBRATED") "AFTER" else
            if (xu == "RECALIBRATION") "BQSR" else
                xu }))

report = ReadGatkReport(report_file)

report$Arguments$Value = as.character(report$Arguments$Value)
report$Arguments = subset(report$Arguments, subset= Argument != "plot_pdf_file")
if (length(levels(data$Recalibration)) > 1) {
    report$Arguments = subset(report$Arguments, subset= Argument != "recalibration_report")
}
report$Arguments$Value[report$Arguments$Value == "null"] = "None"

covariate_rows = report$Arguments$Argument == "covariate"
report$Arguments$Value[covariate_rows] = sapply(strsplit(report$Arguments$Value[covariate_rows], ","), function(x) {
    y = sub("(^.+)Covariate", "\\1", x); paste(y, collapse=",") })

data = within(data, EventType <- factor(EventType, levels = rev(levels(EventType))))

colors = scale_color_manual(values=c("BEFORE"="maroon1", "AFTER"="blue", "BQSR"="black"))
fills = scale_fill_manual(values=c("BEFORE"="maroon1", "AFTER"="blue", "BQSR"="black"))
blank_theme = theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(), panel.background = element_blank(), axis.ticks = element_blank())
vertical_labels = theme(axis.text.x=element_text(angle=90, hjust=0))

#The reference draws a random 2,000 points of each event type, so that the PDF stays small. The same
#here, from a fixed seed, so that two runs draw the same points.
set.seed(0)
AtMost = function(frame, n=2000) {
    return(frame[sample.int(nrow(frame), min(nrow(frame), n)), ])
}

for (cov in levels(data$CovariateName)) {
    d = data[data$CovariateName == cov, ]
    if (cov == "Context") {
        d$CovariateValue = as.character(d$CovariateValue)
        d$CovariateValue = substring(d$CovariateValue, nchar(d$CovariateValue) - 2, nchar(d$CovariateValue))
    } else {
        d$CovariateValue = as.numeric(levels(d$CovariateValue))[as.integer(d$CovariateValue)]
    }
    d = rbind(AtMost(subset(d, EventType == "Base Substitution")),
              AtMost(subset(d, EventType == "Base Insertion")),
              AtMost(subset(d, EventType == "Base Deletion")))

    if (cov != "QualityScore") {
        accuracy = ggplot(d, aes(x=CovariateValue, y=Accuracy, alpha=log10(Observations))) + ylim(min(-10, d$Accuracy), max(10, d$Accuracy)) +
            geom_abline(intercept=0, slope=0, linetype=2) +
            ylab("Quality Score Accuracy") +
            blank_theme
        mean_quality = ggplot(d, aes(x=CovariateValue, y=AverageReportedQuality, alpha=log10(Observations))) +
            ylab("Mean Quality Score") +
            blank_theme
        if (cov == "Cycle") {
            b = accuracy + xlab(paste(cov, "Covariate")) + geom_point(aes(color=Recalibration)) + colors + facet_grid(. ~ EventType) + vertical_labels
            e = mean_quality + xlab(paste(cov, "Covariate")) + ylim(0, max(42, d$AverageReportedQuality)) +
                geom_point(aes(color=Recalibration)) + colors + facet_grid(. ~ EventType) + vertical_labels
        } else {
            c = accuracy + geom_point(aes(color=Recalibration)) + colors + facet_grid(. ~ EventType) + vertical_labels +
                xlab(paste(cov, "Covariate (3 base suffix)"))
            f = mean_quality + xlab(paste(cov, "Covariate (3 base suffix)")) +
                geom_point(aes(color=Recalibration)) + colors + facet_grid(. ~ EventType) + vertical_labels
        }
    } else {
        a = ggplot(d, aes(x=AverageReportedQuality, y=EmpiricalQuality, alpha=log10(Observations))) +
            geom_abline(intercept=0, slope=1, linetype=2) +
            xlab("Reported Quality Score") +
            ylab("Empirical Quality Score") +
            blank_theme + geom_point(aes(color=Recalibration)) + colors + facet_grid(. ~ EventType)
        histogram = ggplot(d, aes(x=CovariateValue)) +
            xlab(paste(cov, "Covariate")) +
            ylab("No. of Observations (area normalized)") +
            blank_theme +
            geom_histogram(aes(fill=Recalibration, weight=Observations, y=after_stat(ndensity)), alpha=0.6, binwidth=1, position="identity") +
            fills + facet_grid(. ~ EventType)
    }
}

#gplots' textplot: a table of text in place of a figure, the header in bold, under a title and a
#subtitle. As textplot shrinks its cex, the text is as large as fits a page of width by height
#inches, at most 3 mm, a monospaced character being 0.6 of its size wide.
TablePage = function(table, title, subtitle=NULL, header=TRUE, width=15, height=9) {
    cells = as.matrix(table)
    if (header) {
        cells = rbind(colnames(table), cells)
    }
    cells[is.na(cells)] = "NA"
    widths = apply(cells, 2, function(column) max(nchar(column))) + 2
    size = min(3, 0.8 * (height - 1.5) * 25.4 / nrow(cells), 0.95 * (width - 1) * 25.4 / (0.6 * sum(widths)))
    frame = data.frame(
        X=rep(cumsum(c(0, head(widths, -1))), each=nrow(cells)),
        Y=rep(seq_len(nrow(cells)), times=ncol(cells)),
        LABEL=as.vector(cells),
        BOLD=rep(seq_len(nrow(cells)) == 1 & header, times=ncol(cells)))
    return(ggplot(frame, aes(x=X, y=Y, label=LABEL, fontface=ifelse(BOLD, "bold", "plain"))) +
        geom_text(hjust=0, family="mono", size=size) +
        scale_y_reverse() +
        coord_cartesian(xlim=c(0, sum(widths)), clip="off") +
        labs(title=title, subtitle=subtitle) +
        theme_void() +
        theme(plot.title=element_text(hjust=0.5, face="bold"), plot.subtitle=element_text(hjust=0.5),
              plot.margin=margin(36, 36, 36, 36)))
}

rt0 = data.frame(
    ReadGroup = report$RecalTable0$ReadGroup,
    EventType = report$RecalTable0$EventType,
    EmpiricalQuality = sprintf("%.1f", report$RecalTable0$EmpiricalQuality),
    EstimatedQReported = sprintf("%.1f", report$RecalTable0$EstimatedQReported),
    Observations = sprintf("%.2e", report$RecalTable0$Observations),
    Errors = sprintf("%.2e", report$RecalTable0$Errors))
#The reference shows it transposed, a column per row, its names down the left.
overall = data.frame(Field=colnames(rt0), t(rt0), check.names=FALSE, stringsAsFactors=FALSE)

pdf(pdf_file, height=9, width=15)
print(TablePage(report$Arguments, "GATK BaseRecalibration report", date()))
print(cowplot::plot_grid(a, b, c, ncol=1))
print(cowplot::plot_grid(histogram, e, f, ncol=1))
print(TablePage(overall, "Overall error rates by event type", header=FALSE))
print(TablePage(report$RecalTable1, "Error rates by event type and initial quality score"))
invisible(dev.off())
