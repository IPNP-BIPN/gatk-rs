#NOTE: the port sources this file first, ahead of whatever library and script the tool runs.
#It is the gatk-rs rewrite's own: the reference has no such step, and a missing package is an
#R error there.

#The status a run ends with when a package is missing, apart from the 1 of any other R error, so
#the port can tell "R cannot draw here" from "the script failed". The port reads the same number.
MISSING_PACKAGES_STATUS = 64

#Nothing is installed: R is optional, and a missing package is named on stderr with the line that
#installs it, so that the port can skip the plot or refuse with that message.
RequirePackages = function(packages) {
    missing_packages = packages[!vapply(packages, requireNamespace, logical(1), quietly=TRUE)]
    if (length(missing_packages) == 0) {
        return(invisible(NULL))
    }
    message(sprintf("The R package%s %s %s not installed. Install with: Rscript -e 'install.packages(c(%s))'",
                    if (length(missing_packages) > 1) "s" else "",
                    paste(missing_packages, collapse=", "),
                    if (length(missing_packages) > 1) "are" else "is",
                    paste(sprintf("\"%s\"", missing_packages), collapse=", ")))
    quit(save="no", status=MISSING_PACKAGES_STATUS, runLast=FALSE)
}

#The "--name=value" arguments the port passes, as a named list of strings: optparse's job, done
#here so that ggplot2 and cowplot are the only packages the plots need.
CommandOptions = function(args = commandArgs(TRUE)) {
    named = regmatches(args, regexec("^--([^=]+)=(.*)$", args))
    named = named[lengths(named) == 3]
    return(setNames(lapply(named, `[`, 3), vapply(named, `[`, character(1), 2)))
}

#A numeric option as optparse's type="double" reads it; as.numeric takes Java's "Infinity" too.
NumericOption = function(options, name) {
    return(as.numeric(options[[name]]))
}

#The one theme of every figure these tools draw.
GatkPlotTheme = function() {
    ggplot2::theme_classic(base_size=10) +
        ggplot2::theme(plot.title=ggplot2::element_text(hjust=0.5, face="bold"),
                       legend.position="bottom")
}
