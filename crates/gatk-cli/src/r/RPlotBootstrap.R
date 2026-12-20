#NOTE: the port sources this file first, ahead of whatever library and script the tool runs.
#It is the gatk-rs rewrite's own: the reference has no such step, and a missing package is an
#R error there.

#The status a run ends with when a package is missing, apart from the 1 of any other R error, so
#the port can tell "R cannot draw here" from "the script failed". The port reads the same number.
MISSING_PACKAGES_STATUS = 64

#Missing packages are installed into the user's library from a dated snapshot of the Posit
#Package Manager, so every machine gets the same versions; binaries where it has them.
R_PACKAGE_SNAPSHOT = "2026-12-01"
R_PACKAGE_REPOSITORY = "https://packagemanager.posit.co/cran"

#GATK_RS_NO_R_INSTALL or PICARD_RS_NO_R_INSTALL set to anything but "" or "0" turns the install
#off, for offline and locked-down hosts. The file is shared by both ports, hence both names.
RInstallAllowed = function() {
    off = c(Sys.getenv("GATK_RS_NO_R_INSTALL"), Sys.getenv("PICARD_RS_NO_R_INSTALL"))
    return(!any(nzchar(off) & off != "0"))
}

#The snapshot's URL: on Linux, the distribution's binary repository when os-release names one.
SnapshotRepository = function() {
    codename = ""
    if (Sys.info()[["sysname"]] == "Linux" && file.exists("/etc/os-release")) {
        line = grep("^VERSION_CODENAME=", readLines("/etc/os-release", warn=FALSE), value=TRUE)
        if (length(line) == 1) codename = gsub("\"", "", sub("^VERSION_CODENAME=", "", line))
    }
    if (nzchar(codename)) {
        #The manager serves Linux binaries only to a client that says which R it is.
        options(HTTPUserAgent=sprintf("R/%s R (%s)", getRversion(),
                                      paste(getRversion(), R.version$platform, R.version$arch, R.version$os)))
        return(sprintf("%s/__linux__/%s/%s", R_PACKAGE_REPOSITORY, codename, R_PACKAGE_SNAPSHOT))
    }
    return(sprintf("%s/%s", R_PACKAGE_REPOSITORY, R_PACKAGE_SNAPSHOT))
}

#Installs one package and what it needs into the user's library, never the system one, after one
#line on stderr. Returns whether it loads afterwards; a failed install is a warning in R, not an
#error, so the load is the test.
InstallFromSnapshot = function(package) {
    library_dir = path.expand(Sys.getenv("R_LIBS_USER"))
    if (!nzchar(library_dir)) return(FALSE)
    return(tryCatch({
        dir.create(library_dir, recursive=TRUE, showWarnings=FALSE)
        .libPaths(c(library_dir, .libPaths()))
        repository = SnapshotRepository()
        available = available.packages(repos=repository)
        if (!(package %in% rownames(available))) return(FALSE)
        message(sprintf("Installing the R package %s %s into %s", package, available[package, "Version"], library_dir))
        suppressWarnings(utils::install.packages(package, lib=library_dir, repos=repository, quiet=TRUE))
        requireNamespace(package, quietly=TRUE)
    }, error=function(e) FALSE))
}

#The packages still missing after the install, if it is allowed. `present` and `install` are
#parameters so the decision can be tested without a network.
MissingPackages = function(packages, present=function(p) requireNamespace(p, quietly=TRUE),
                           install=InstallFromSnapshot, allowed=RInstallAllowed()) {
    missing_packages = packages[!vapply(packages, present, logical(1))]
    if (allowed) {
        missing_packages = missing_packages[!vapply(missing_packages, install, logical(1))]
    }
    return(missing_packages)
}

#A package that is still missing is named on stderr with the line that installs it, so that the
#port can skip the plot or refuse with that message.
RequirePackages = function(packages, ...) {
    missing_packages = MissingPackages(packages, ...)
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
