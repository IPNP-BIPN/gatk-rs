//! The tools that stop at an interpreter: two R plots, the gCNV tools, `NVScoreVariants` and the
//! scalable VQSR's two.
//!
//! The pinned image has neither `Rscript` nor `python`, so what can be measured there is everything
//! the reference does on the way and the user error it ends on. That much is ported, in the
//! reference's order. For python, on a machine that has the interpreter the reference would go on
//! to run a script this port does not carry, and the port says so in its own words rather than
//! writing anything that could pass for the answer.
//!
//! R stays R, and is optional. A device-level raster of `png(type="cairo")` is the only thing the
//! plots produce, so the Java side's arguments, file names and exit status are kept and the
//! scripts behind them are rewritten on ggplot2 and cowplot, and nothing else, under `src/r/`,
//! embedded here and run the way `RScriptExecutor` runs its own. Without R or a package, a plot
//! that is the tool's output is refused and any other is skipped with a warning (docs/plots.md).
//! `tools/readfilter-conformance/RPlotsDump.java` measures them against the reference's.
//!
//! * **the plots** check their arguments, read and cross-check every input, and only then does
//!   `RScriptExecutor.exec` look for its executable;
//! * **`DetermineGermlineContigPloidy`, `GermlineCNVCaller`, `NVScoreVariants`** import a package
//!   in `onStartup`, before `doWork`, so only the parser can refuse first;
//! * **`PostprocessGermlineCNVCalls`** runs `GATKTool.onStartup` ahead of that import, and `-L`
//!   there resolves against the dictionary of the shards' interval lists;
//! * **`TrainVariantAnnotationsModel`** reads the annotation names only to compare them with the
//!   unlabeled file's, and `JAVA_BGMM` and `PYTHON_SCRIPT` read every matrix before they fail. The
//!   default backend is not a script here: see below;
//! * **`ScoreVariantAnnotations`** is `ExtractVariantAnnotations`' walker with a backend after the
//!   header, a pass and an annotations file before its first script, and a VCF when the pass
//!   extracted nothing and no script is needed.
//!
//! `PYTHON_IFOREST`'s script is ported: the fit, the scores and the pickle are the same numbers
//! scikit-learn 1.3.2 gets, measured in `docs/python-tools.md`. The tool still refuses as the
//! reference does where `python` or its packages are missing, because those refusals are the
//! reference's answer on such a machine. What the script does not get is the temporary name of
//! its own file, so the pickle holds zeros where the reference's holds a random number.
//!
//! `runners_gcnv.rs` is `DetermineGermlineContigPloidy`'s and `GermlineCNVCaller`'s Java,
//! `runners_postprocess_gcnv.rs` `PostprocessGermlineCNVCalls`'. `DetermineGermlineContigPloidy`
//! runs its scripts natively (`gatk_tools::gcnv_ploidy`, docs/gcnv-native.md); the other two hand
//! gcnvkernel GATK's own scripts (`src/python/`, verbatim), as the reference does, and the
//! segmenter's native port (`gatk_tools::gcnv_segments`) stays a library for now.
use super::extract_variant_annotations_runner::{
    datum, labelled_walker_start, looked_up, metadata, open_resources, reduced, site,
    validate_output_files, write_annotations, Columns, LabelledStart, Resource,
};
use super::*;
use gatk_engine::temporary::make_in;
use gatk_tools::create_read_count_panel_of_normals::MAXIMUM_CHUNK_SIZE;
use gatk_tools::empirical_distribution::EmpiricalDistribution;
use gatk_tools::extract_variant_annotations as extract;
use gatk_tools::h5py_scores;
use gatk_tools::hdf5_reader::Hdf5Reader;
use gatk_tools::hdf5_writer::Hdf5File;
use gatk_tools::isolation_forest::{self, Hyperparameters};
use gatk_tools::model_segments_models::{illegal, Span};
use gatk_tools::model_segments_tool as tables;
use gatk_tools::scorer_pickle;
use htsjdk_bam::header::SequenceRecord;

const NOT_IMPLEMENTED: &str = "org.apache.commons.lang3.NotImplementedException";
const BGMM_NOT_IMPLEMENTED: &str = "BGMM module will be implemented in separate PR.";
const GATK_EXCEPTION: &str = "org.broadinstitute.hellbender.exceptions.GATKException";
const R_SCRIPT_EXCEPTION: &str = "org.broadinstitute.hellbender.utils.R.RScriptExecutorException";
const PYTHON_SCRIPT_EXCEPTION: &str =
    "org.broadinstitute.hellbender.utils.python.PythonScriptExecutorException";

/// `PlottingUtils`' defaults.
const DEFAULT_MAXIMUM_COPY_RATIO: f64 = 4.0;
const DEFAULT_POINT_SIZE_COPY_RATIO: f64 = 0.2;
const DEFAULT_POINT_SIZE_ALLELE_FRACTION: f64 = 0.4;

/// `RuntimeUtils.which`: a file of that name in any directory of the path.
fn on_the_path(executable: &str) -> bool {
    std::env::var_os("PATH").is_some_and(|path| {
        std::env::split_paths(&path).any(|directory| directory.join(executable).exists())
    })
}

/// `MummerExecutor.executeMummer`: the differences of two FASTAs of one sequence, as the table
/// `show-snps` writes. GATK unpacks MUMmer 4.0.0rc1 from its jar; here the three programs are
/// optional and looked for on the path, as `Rscript` is.
pub(super) fn mummer_snps(
    first: &std::path::Path,
    second: &std::path::Path,
    directory: &std::path::Path,
) -> Result<String, Thrown> {
    const PROGRAMS: [&str; 3] = ["nucmer", "delta-filter", "show-snps"];
    let missing: Vec<&str> = PROGRAMS
        .into_iter()
        .filter(|program| !on_the_path(program))
        .collect();
    if !missing.is_empty() {
        return Err(Thrown::user(format!(
            "Unable to run MUMmer aligner: {} not found on the environment ${{PATH}}\n\
             MUMmer 4 is optional: --base-comparison FULL_ALIGNMENT needs its nucmer, delta-filter \
             and show-snps (conda install -c bioconda mummer4, or brew install mummer).",
            missing.join(", ")
        )));
    }
    let run = |program: &str, arguments: &[&std::ffi::OsStr]| {
        let output = std::process::Command::new(program)
            .args(arguments)
            .stdin(std::process::Stdio::null())
            .output()
            .map_err(|error| {
                Thrown::non_user(GATK_EXCEPTION, format!("Unable to run {program}: {error}"))
            })?;
        if !output.status.success() {
            return Err(Thrown::user(format!(
                "Error running {program}. Exit with code {}\n{}",
                output.status.code().unwrap_or(-1),
                captured(&output.stderr).trim()
            )));
        }
        Ok(output.stdout)
    };
    let delta = directory.join("deltaFile");
    run(
        PROGRAMS[0],
        &[
            "--mum".as_ref(),
            "-p".as_ref(),
            delta.as_ref(),
            first.as_ref(),
            second.as_ref(),
        ],
    )?;
    let filtered = directory.join("filtered.delta");
    let kept = run(
        PROGRAMS[1],
        &["-1".as_ref(), directory.join("deltaFile.delta").as_ref()],
    )?;
    std::fs::write(&filtered, kept)
        .map_err(|error| Thrown::non_user(GATK_EXCEPTION, error.to_string()))?;
    let table = run(PROGRAMS[2], &["-rlTH".as_ref(), filtered.as_ref()])?;
    Ok(String::from_utf8_lossy(&table).into_owned())
}

/// `ScriptExecutor.executableMissing`, or the port's limit where the executable exists.
fn stop_at(executable: &str, what_is_not_ported: &str) -> Thrown {
    if on_the_path(executable) {
        return Thrown::non_user(
            PORT_LIMITATION,
            format!("{what_is_not_ported} is not ported. This message is the port's own and not GATK's."),
        );
    }
    executable_missing(executable)
}

/// `ScriptExecutor.executableMissing`.
fn executable_missing(executable: &str) -> Thrown {
    Thrown::user(format!(
        "Unable to execute {executable} command: Please add the {executable} directory to your \
         environment ${{PATH}}"
    ))
}

/// `PythonScriptExecutor.checkPythonEnvironmentForPackage`, whose constructor is what fails.
fn import_stop(package: &str) -> Thrown {
    stop_at("python", &format!("A Python environment with {package}"))
}

/// A refusal in the port's words, where the reference's script would go on or fail in its own.
fn port_limit(what: impl std::fmt::Display) -> Thrown {
    Thrown::non_user(
        PORT_LIMITATION,
        format!("{what} is not ported. This message is the port's own and not GATK's."),
    )
}

/// The five `checkPythonEnvironmentForPackage` of the default backend.
fn check_isolation_forest_packages() -> Result<(), Thrown> {
    check_python_packages(&["argparse", "h5py", "numpy", "sklearn", "dill"])
}

/// `PythonScriptExecutor.checkPythonEnvironmentForPackage`, package by package: the reference's
/// answer on a machine without `python` or without the package, which the port gives too. One
/// interpreter that imports them all, as a sound environment does, has answered for each.
fn check_python_packages(packages: &[&str]) -> Result<(), Thrown> {
    let imports = |script: String| {
        std::process::Command::new("python")
            .args(["-c", &script])
            .stdout(std::process::Stdio::null())
            .stderr(std::process::Stdio::null())
            .status()
            .is_ok_and(|status| status.success())
    };
    if on_the_path("python") && imports(format!("import {}\n", packages.join(", "))) {
        return Ok(());
    }
    for package in packages {
        if !on_the_path("python") {
            return Err(import_stop(package));
        }
        if !imports(format!("import {package}\n")) {
            return Err(Thrown::non_user(
                "java.lang.RuntimeException",
                format!(
                    "A required Python package (\"{package}\") could not be imported into the \
                     Python environment. This tool requires that the GATK Python environment is \
                     properly established and activated. Please refer to GATK README.md file for \
                     instructions on setting up the GATK Python environment."
                ),
            ));
        }
    }
    Ok(())
}

/// `IOUtils.canReadFile`, which `Utils.nonNull` guards.
fn can_read_file(path: Option<&str>) -> Result<(), Thrown> {
    let Some(path) = path else {
        return Err(illegal("Unexpected null file reference."));
    };
    tables::can_read_file(path)
}

/// `CopyNumberArgumentValidationUtils.validateAndPrepareOutputDirectories`, one level only.
fn prepare_output_directory(path: &str) -> Result<(), Thrown> {
    if std::path::Path::new(path).exists() {
        return Ok(());
    }
    std::fs::create_dir(path).map_err(|_| {
        Thrown::user(format!(
            "Couldn't write file {} because : The output directory does not exist and could not \
             be created.",
            java_absolute_path(path)
        ))
    })
}

/// `Utils.nonEmpty(String)`.
fn non_empty(text: &str) -> Result<(), Thrown> {
    if text.is_empty() {
        return Err(illegal(
            "The string is empty: string must not be null or empty",
        ));
    }
    Ok(())
}

/// `ReferenceUtils.loadFastaDictionary(File)`.
fn load_fasta_dictionary(path: &str) -> Result<Vec<SequenceRecord>, Thrown> {
    let absolute = java_absolute_path(path);
    // `GATKPath.getInputStream`, which names the path as given and as a URI. shortcut: the URI is
    // not percent-encoded, which a path with a space or a `%` would need.
    let text = std::fs::read_to_string(path).map_err(|_| {
        Thrown::non_user(
            "java.lang.RuntimeException",
            format!("Could not create open input stream for {absolute} (as URI file://{absolute})"),
        )
    })?;
    let header = htsjdk_bam::reader::parse_header_text(&text);
    if header.sequences.is_empty() {
        return Err(Thrown {
            failure: Failure::User,
            exception: "org.broadinstitute.hellbender.exceptions.UserException$MalformedFile",
            message: Some(format!(
                "Unknown file is malformed: Could not read sequence dictionary from given fasta \
                 file {absolute}"
            )),
        });
    }
    Ok(header.sequences)
}

/// `PlottingUtils.getContigLengthMap`.
fn contig_length_map(
    dictionary: &[SequenceRecord],
    minimum: i32,
) -> Result<Vec<(String, i32)>, Thrown> {
    if dictionary
        .iter()
        .any(|sequence| sequence.name.contains("CONTIG_DELIMITER"))
    {
        return Err(illegal("Contig names cannot contain \"CONTIG_DELIMITER\"."));
    }
    let map: Vec<(String, i32)> = dictionary
        .iter()
        .filter(|sequence| sequence.length >= minimum)
        .map(|sequence| (sequence.name.clone(), sequence.length))
        .collect();
    if map.is_empty() {
        return Err(illegal(
            "There must be at least one contig above the threshold length in the sequence \
             dictionary.",
        ));
    }
    Ok(map)
}

/// `PlottingUtils.validateContigs`: a position past the plotted contig's end. A contig the
/// dictionary leaves out is only the reference's warning.
fn validate_contigs(map: &[(String, i32)], spans: &[Span], file: &str) -> Result<(), Thrown> {
    let beyond = spans.iter().any(|span| {
        map.iter()
            .any(|(contig, length)| *contig == span.contig && span.end > *length)
    });
    if beyond {
        return Err(illegal(format!(
            "Position present in the file {file} exceeds contig length in the sequence dictionary."
        )));
    }
    Ok(())
}

fn minimum_contig_length(parser: &Parser) -> i32 {
    number_or(parser, "minimum-contig-length", 1_000_000)
}

fn require(parser: &Parser, name: &str) -> String {
    argument(parser, name).expect("a required argument")
}

/// The bootstrap every script starts from: it names a missing package and ends with
/// [`MISSING_R_PACKAGES`], and reads the `--name=value` arguments.
pub(super) const R_BOOTSTRAP: RScript = RScript {
    name: "RPlotBootstrap.R",
    text: include_str!("r/RPlotBootstrap.R"),
};
const CNV_PLOTTING_LIBRARY: RScript = RScript {
    name: "CNVPlottingLibrary.R",
    text: include_str!("r/CNVPlottingLibrary.R"),
};
const PLOT_DENOISED_COPY_RATIOS: RScript = RScript {
    name: "PlotDenoisedCopyRatios.R",
    text: include_str!("r/PlotDenoisedCopyRatios.R"),
};
const PLOT_MODELED_SEGMENTS: RScript = RScript {
    name: "PlotModeledSegments.R",
    text: include_str!("r/PlotModeledSegments.R"),
};
const PLOT_ALLELE_FREQUENCY_QC: RScript = RScript {
    name: "plotAlleleFrequencyQC.R",
    text: include_str!("r/plotAlleleFrequencyQC.R"),
};

/// The status `RPlotBootstrap.R` ends with when ggplot2 or cowplot is missing.
const MISSING_R_PACKAGES: i32 = 64;

/// What R needs to draw the plots, said wherever it cannot.
const R_INSTALL_HINT: &str = "R is optional: the plots need Rscript with the ggplot2 and cowplot \
     packages, which a plot installs into R_LIBS_USER unless GATK_RS_NO_R_INSTALL is set \
     (Rscript -e 'install.packages(c(\"ggplot2\", \"cowplot\"))').";

/// Whether a plot is all a run writes, and so whether a run that cannot draw it fails.
#[derive(Clone, Copy, PartialEq, Eq)]
pub(super) enum PlotRole {
    /// The plot is the tool's output: no R, no result, and the run fails.
    Output,
    /// The plot is beside outputs already written: without R it is skipped with a warning.
    Extra,
}

/// What GATK's metrics chart scripts share: the metrics file's histogram, the title, the spikes.
const METRICS_CHART_LIBRARY: RScript = RScript {
    name: "MetricsChartLibrary.R",
    text: include_str!("r/MetricsChartLibrary.R"),
};
/// `MeanQualityByCycleSpark`'s chart.
pub(super) const MEAN_QUALITY_BY_CYCLE: RScript = RScript {
    name: "meanQualityByCycle.R",
    text: include_str!("r/meanQualityByCycle.R"),
};
/// `QualityScoreDistributionSpark`'s chart.
pub(super) const QUALITY_SCORE_DISTRIBUTION: RScript = RScript {
    name: "qualityScoreDistribution.R",
    text: include_str!("r/qualityScoreDistribution.R"),
};
/// `InsertSizeMetricsCollector`'s histograms, a page per level.
pub(super) const INSERT_SIZE_HISTOGRAM: RScript = RScript {
    name: "insertSizeHistogram.R",
    text: include_str!("r/insertSizeHistogram.R"),
};
/// `RecalUtils.generatePlots`' five pages.
const BQSR: RScript = RScript {
    name: "BQSR.R",
    text: include_str!("r/BQSR.R"),
};

/// A metrics tool's chart, from the metrics file it has just written: the script's arguments are
/// the reference's, the metrics file first and the chart second. The metrics are the tool's
/// output, so without R the chart is skipped.
pub(super) fn draw_metrics_chart(script: RScript, args: &[String]) -> Result<(), Thrown> {
    run_r_scripts(
        &[R_BOOTSTRAP, METRICS_CHART_LIBRARY, script],
        args,
        PlotRole::Extra,
    )
}

/// `RecalUtils.generatePlots`: the csv, the first report as the example its arguments come from,
/// and the PDF.
pub(super) fn draw_recalibration_plots(
    csv: &str,
    report: &str,
    pdf: &str,
    role: PlotRole,
) -> Result<(), Thrown> {
    run_r_scripts(
        &[R_BOOTSTRAP, BQSR],
        &[
            java_absolute_path(csv),
            java_absolute_path(report),
            java_absolute_path(pdf),
        ],
        role,
    )
}

/// What `ProcessSettings.setBufferSize` keeps of each stream of a script.
const SCRIPT_OUTPUT_BUFFER: usize = 8192;

/// A script the binary carries.
pub(super) struct RScript {
    name: &'static str,
    text: &'static str,
}

/// `CopyNumberArgumentValidationUtils.getCanonicalPath`, where a file not written yet still has
/// one.
fn canonical_path(path: &str) -> String {
    let absolute = std::path::PathBuf::from(java_absolute_path(path));
    if let Ok(canonical) = absolute.canonicalize() {
        return canonical.display().to_string();
    }
    match (absolute.parent(), absolute.file_name()) {
        (Some(parent), Some(name)) => parent
            .canonicalize()
            .map_or(absolute.clone(), |parent| parent.join(name))
            .display()
            .to_string(),
        _ => absolute.display().to_string(),
    }
}

/// The directory `RScriptExecutor.exec` writes a script's resources into, gone when it drops.
pub(super) struct ScriptDirectory(pub(super) std::path::PathBuf);

impl ScriptDirectory {
    fn new() -> Result<Self, Thrown> {
        Self::under(&std::env::temp_dir().display().to_string(), "gatk-rs-r.")
    }

    /// `IOUtils.createTempDir(prefix)`, in `tmp_dir`.
    pub(super) fn under(tmp_dir: &str, prefix: &str) -> Result<Self, Thrown> {
        let tmp_dir = std::path::Path::new(tmp_dir);
        std::fs::create_dir_all(tmp_dir)
            .and_then(|()| make_in(tmp_dir, prefix, "", |path| std::fs::create_dir(path)))
            .map(|(directory, ())| Self(directory))
            .map_err(|error| Thrown::non_user(GATK_EXCEPTION, error.to_string()))
    }
}

impl Drop for ScriptDirectory {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

/// The first bytes of a stream, as `HardThresholdingOutputStream` leaves them.
fn captured(bytes: &[u8]) -> String {
    String::from_utf8_lossy(&bytes[..bytes.len().min(SCRIPT_OUTPUT_BUFFER)]).to_string()
}

/// `RScriptExecutor.exec`: the scripts into temporary files, one `source` each in an `-e`, and the
/// arguments after it. The executable is looked for here and not when the tool starts. R is
/// optional: without `Rscript`, or with a package missing, an [`PlotRole::Extra`] plot is skipped
/// with a warning and an [`PlotRole::Output`] one is the reference's refusal with the install line
/// after it. Any other status than nought is the executor's exception: the status is the only
/// thing the Java side reads, and the script's output only goes into the message.
pub(super) fn run_r_scripts(
    scripts: &[RScript],
    args: &[String],
    role: PlotRole,
) -> Result<(), Thrown> {
    if !on_the_path("Rscript") {
        return cannot_draw(
            "Unable to execute Rscript command: Please add the Rscript directory to your \
             environment ${PATH}",
            role,
        );
    }
    let directory = ScriptDirectory::new()?;
    let mut expression = format!("tempLibDir = '{}';", directory.0.display());
    for script in scripts {
        let path = directory.0.join(script.name);
        std::fs::write(&path, script.text)
            .map_err(|error| Thrown::non_user(GATK_EXCEPTION, error.to_string()))?;
        expression.push_str(&format!("source('{}');", path.display()));
    }
    let output = std::process::Command::new("Rscript")
        .arg("-e")
        .arg(&expression)
        .args(args)
        .stdin(std::process::Stdio::null())
        .output()
        .map_err(|error| {
            Thrown::non_user(
                GATK_EXCEPTION,
                format!("Unable to run Rscript -e {expression}: {error}"),
            )
        })?;
    if output.status.code() == Some(MISSING_R_PACKAGES) {
        return cannot_draw(captured(&output.stderr).trim(), role);
    }
    script_failure(
        R_SCRIPT_EXCEPTION,
        &format!("Rscript -e {expression} {}", args.join(" ")),
        &output,
    )
}

/// A plot R cannot draw here: the run's refusal, or a warning and nothing else.
fn cannot_draw(reason: &str, role: PlotRole) -> Result<(), Thrown> {
    match role {
        PlotRole::Output => Err(Thrown::user(format!("{reason}\n{R_INSTALL_HINT}"))),
        PlotRole::Extra => {
            eprintln!(
                "WARN  RScriptExecutor - {reason}\nThe plot is skipped; every other output is \
                 written. {R_INSTALL_HINT}"
            );
            Ok(())
        }
    }
}

/// `ScriptExecutor.getExceptionMessageFromScriptError`, as the executor's exception, where the
/// script ended with a status other than nought.
fn script_failure(
    exception: &'static str,
    command_line: &str,
    output: &std::process::Output,
) -> Result<(), Thrown> {
    if output.status.success() {
        return Ok(());
    }
    // A signal has no code of its own, and Java reads 128 plus the signal for it.
    let status = output.status.code().unwrap_or_else(|| {
        128 + std::os::unix::process::ExitStatusExt::signal(&output.status).unwrap_or(0)
    });
    let terminated = if status == 137 {
        "\nThe exit code indicates that the process was terminated. This may mean the process \
         requires additional memory.\n"
    } else {
        ""
    };
    let executable = command_line.split(' ').next().unwrap_or_default();
    Err(Thrown::non_user(
        exception,
        format!(
            "\n{executable} exited with {status}\nCommand Line: {command_line}{terminated}\nStdout: {}\nStderr: {}",
            captured(&output.stdout),
            captured(&output.stderr)
        ),
    ))
}

/// `PythonScriptExecutor(true).executeScriptAndGetOutput(script, null, args)`, and the caller's
/// refusal of a status other than nought. The script's output only goes into that message.
fn run_python_script(script: &str, args: &[String]) -> Result<(), Thrown> {
    let (output, command_line) = python_output(script, args)?;
    script_failure(PYTHON_SCRIPT_EXCEPTION, &command_line, &output)
}

/// `executeScriptAndGetOutput`: the process's output and the command line it ran.
fn python_output(script: &str, args: &[String]) -> Result<(std::process::Output, String), Thrown> {
    if !on_the_path("python") {
        return Err(executable_missing("python"));
    }
    // `pythonScriptFile.getAbsolutePath()`, which `validateAndBuildCommand` judges by its suffix.
    let script = java_absolute_path(script);
    if !script.ends_with(".py") {
        return Err(illegal(format!(
            "Python script name ({script}) must end with \".py\""
        )));
    }
    let output = std::process::Command::new("python")
        .arg(&script)
        .args(args)
        .stdin(std::process::Stdio::null())
        .output()
        .map_err(|error| Thrown::non_user(GATK_EXCEPTION, error.to_string()))?;
    let command_line = std::iter::once(format!("python {script}"))
        .chain(args.iter().cloned())
        .collect::<Vec<_>>()
        .join(" ");
    Ok((output, command_line))
}

/// One of GATK's own scripts, carried verbatim.
struct PythonResource {
    name: &'static str,
    text: &'static str,
}

/// `IOUtils.writeTempResource`: `<name>.<n>.py` in `java.io.tmpdir`, gone when it drops.
fn python_resource(tmp_dir: &str, script: &PythonResource) -> Result<TempFile, Thrown> {
    let base = script.name.trim_end_matches(".py");
    let temp = TempFile::new(tmp_dir, &format!("{base}."), ".py")?;
    write_file(&temp.0, script.text.as_bytes())?;
    Ok(temp)
}

/// `IOUtils.createTempFile`: `File.createTempFile` in `java.io.tmpdir`, so the file exists, empty,
/// and `deleteOnExit`, which here is when it drops.
struct TempFile(String);

impl TempFile {
    fn new(tmp_dir: &str, prefix: &str, suffix: &str) -> Result<Self, Thrown> {
        let directory = std::path::Path::new(tmp_dir);
        make_in(directory, prefix, suffix, |path| {
            std::fs::File::create_new(path)
        })
        .map(|(path, _)| Self(path.display().to_string()))
        .map_err(|error| Thrown::non_user(PORT_FAILURE, format!("{tmp_dir}: {error}")))
    }
}

impl Drop for TempFile {
    fn drop(&mut self) {
        let _ = std::fs::remove_file(&self.0);
    }
}

/// `java.io.tmpdir`, which `--tmp-dir` sets.
pub(super) fn java_tmp_dir(parser: &Parser) -> String {
    match argument(parser, "tmp-dir") {
        Some(dir) => std::path::absolute(&dir).map_or(dir, |path| path.display().to_string()),
        None => "/tmp".to_string(),
    }
}

/// `LabeledVariantAnnotationsData.subsetAnnotationsToTemporaryFile`'s file, once `subset` has
/// made its checks.
fn subset_file(tmp_dir: &str, names: &[String], rows: &[&Vec<f64>]) -> Result<TempFile, Thrown> {
    let temp = TempFile::new(tmp_dir, "subset.annot", ".hdf5")?;
    let mut file = Hdf5File::new();
    let values = rows.iter().flat_map(|row| row.iter().copied()).collect();
    write_annotations(&mut file, names, values, MAXIMUM_CHUNK_SIZE);
    write_file(&temp.0, &file.to_bytes())?;
    Ok(temp)
}

/// `PythonVariantAnnotationsScorer.score`: the script, handed the scorer and where to write.
fn python_score(script: &str, annotations: &str, scorer: &str, scores: &str) -> Result<(), Thrown> {
    run_python_script(
        script,
        &[
            format!("--annotations_file={}", canonical_path(annotations)),
            format!("--scorer_pkl_file={}", canonical_path(scorer)),
            format!("--output_scores_file={}", canonical_path(scores)),
        ],
    )
}

/// `AlleleFrequencyQC.onTraversalSuccess`'s executor: the report, the metrics file and the sample.
pub(super) fn plot_allele_frequency_qc(
    report: &str,
    debug_file: Option<&str>,
    metrics: &str,
    sample: &str,
) -> Result<(), Thrown> {
    // With no --debug-file the report is a temporary file the run deletes.
    let temporary = ScriptDirectory::new()?;
    let report_path = match debug_file {
        Some(path) => java_absolute_path(path),
        None => {
            let path = temporary.0.join("variant_eval.txt");
            std::fs::write(&path, report)
                .map_err(|error| Thrown::non_user(GATK_EXCEPTION, error.to_string()))?;
            path.display().to_string()
        }
    };
    run_r_scripts(
        &[R_BOOTSTRAP, PLOT_ALLELE_FREQUENCY_QC],
        &[report_path, java_absolute_path(metrics), sample.to_string()],
        PlotRole::Extra,
    )
}

/// `CONTIG_DELIMITER`-joined, as both copy-number scripts read them.
fn contig_arguments(map: &[(String, i32)]) -> Vec<String> {
    let names: Vec<&str> = map.iter().map(|(name, _)| name.as_str()).collect();
    let lengths: Vec<String> = map.iter().map(|(_, length)| length.to_string()).collect();
    vec![
        format!("--contig_names={}", names.join("CONTIG_DELIMITER")),
        format!("--contig_lengths={}", lengths.join("CONTIG_DELIMITER")),
    ]
}

/// `Double.toString`, which is how the executor's arguments carry the numbers.
fn double_argument(parser: &Parser, name: &str, default: f64) -> String {
    gatk_engine::tsv_table::java_double_to_string(double_or(parser, name, default))
}

/// `PlotDenoisedCopyRatios.doWork`.
pub fn plot_denoised_copy_ratios(parser: &Parser) -> Outcome {
    let standardized = require(parser, "standardized-copy-ratios");
    let denoised = require(parser, "denoised-copy-ratios");
    let dictionary = require(parser, "sequence-dictionary");
    // `validateArguments`: a missing input passes `validateInputs` and is refused when it is read.
    let prefix = argument(parser, "output-prefix").unwrap_or_default();
    non_empty(&prefix)?;
    let output = require(parser, "output");
    prepare_output_directory(&output)?;

    let standardized_ratios = tables::read_copy_ratios(&standardized)?;
    let denoised_ratios = tables::read_copy_ratios(&denoised)?;
    if standardized_ratios.spans() != denoised_ratios.spans() {
        return Err(illegal("Intervals in input files must be identical."));
    }
    if standardized_ratios.metadata != denoised_ratios.metadata {
        return Err(illegal("Metadata do not match."));
    }

    let to_plot = load_fasta_dictionary(&dictionary)?;
    let map = contig_length_map(&to_plot, minimum_contig_length(parser))?;
    validate_contigs(&map, &standardized_ratios.spans(), &standardized)?;
    validate_contigs(&map, &denoised_ratios.spans(), &denoised)?;

    // `writeDenoisingPlots`. The sample is the copy ratios' own, and the directory ends in a slash.
    let mut args = vec![
        format!("--sample_name={}", standardized_ratios.metadata.sample),
        format!(
            "--standardized_copy_ratios_file={}",
            canonical_path(&standardized)
        ),
        format!("--denoised_copy_ratios_file={}", canonical_path(&denoised)),
    ];
    args.extend(contig_arguments(&map));
    args.extend([
        format!(
            "--maximum_copy_ratio={}",
            double_argument(parser, "maximum-copy-ratio", DEFAULT_MAXIMUM_COPY_RATIO)
        ),
        format!(
            "--point_size_copy_ratio={}",
            double_argument(
                parser,
                "point-size-copy-ratio",
                DEFAULT_POINT_SIZE_COPY_RATIO
            )
        ),
        format!("--output_dir={}/", canonical_path(&output)),
        format!("--output_prefix={prefix}"),
    ]);
    run_r_scripts(
        &[R_BOOTSTRAP, CNV_PLOTTING_LIBRARY, PLOT_DENOISED_COPY_RATIOS],
        &args,
        PlotRole::Output,
    )?;
    Ok(None)
}

/// `PlotModeledSegments.validateNumPointsPerContig`, one kind of point: every contig the segments
/// name, with the points the other file has there.
fn validate_points(
    segments: &[(String, i32)],
    points: &[String],
    message: &str,
) -> Result<(), Thrown> {
    let mut contigs: Vec<&String> = Vec::new();
    for (contig, _) in segments {
        if !contigs.contains(&contig) {
            contigs.push(contig);
        }
    }
    let consistent = contigs.iter().all(|contig| {
        let claimed: i32 = segments
            .iter()
            .filter(|(other, _)| other == *contig)
            .map(|(_, count)| *count)
            .sum();
        let found = points.iter().filter(|other| other == contig).count() as i32;
        claimed == found
    });
    if consistent {
        Ok(())
    } else {
        Err(illegal(message))
    }
}

/// `PlotModeledSegments.doWork`.
pub fn plot_modeled_segments(parser: &Parser) -> Outcome {
    let denoised = argument(parser, "denoised-copy-ratios");
    let allelic = argument(parser, "allelic-counts");
    let segments = require(parser, "segments");
    let dictionary = require(parser, "sequence-dictionary");
    if denoised.is_none() && allelic.is_none() {
        return Err(illegal(
            "Must provide at least a denoised-copy-ratios file or an allelic-counts file.",
        ));
    }
    let prefix = argument(parser, "output-prefix").unwrap_or_default();
    non_empty(&prefix)?;
    let output = require(parser, "output");
    prepare_output_directory(&output)?;

    let ratios = denoised
        .as_deref()
        .map(tables::read_copy_ratios)
        .transpose()?;
    let counts = allelic
        .as_deref()
        .map(tables::read_allelic_counts)
        .transpose()?;
    let modeled = tables::read_modeled_segments(&segments)?;

    // `getValidatedMetadata`.
    if ratios
        .as_ref()
        .is_some_and(|r| r.metadata != modeled.metadata)
        || counts
            .as_ref()
            .is_some_and(|c| c.metadata != modeled.metadata)
    {
        return Err(illegal("Metadata do not match."));
    }

    if let Some(ratios) = &ratios {
        let claimed: Vec<(String, i32)> = modeled
            .records
            .iter()
            .map(|record| (record.span.contig.clone(), record.num_points_copy_ratio))
            .collect();
        let points: Vec<String> = ratios.spans().into_iter().map(|span| span.contig).collect();
        validate_points(
            &claimed,
            &points,
            "Number of denoised-copy-ratio points in input modeled-segments file is inconsistent \
             with that in input denoised-copy-ratios file.",
        )?;
    }
    if let Some(counts) = &counts {
        let claimed: Vec<(String, i32)> = modeled
            .records
            .iter()
            .map(|record| {
                (
                    record.span.contig.clone(),
                    record.num_points_allele_fraction,
                )
            })
            .collect();
        let points: Vec<String> = counts.sites().into_iter().map(|site| site.0).collect();
        validate_points(
            &claimed,
            &points,
            "Number of allelic-count points in input modeled-segments file is inconsistent with \
             that in input heterozygous allelic-counts file.",
        )?;
    }

    let to_plot = load_fasta_dictionary(&dictionary)?;
    let map = contig_length_map(&to_plot, minimum_contig_length(parser))?;
    if let (Some(ratios), Some(path)) = (&ratios, &denoised) {
        validate_contigs(&map, &ratios.spans(), path)?;
    }
    if let (Some(counts), Some(path)) = (&counts, &allelic) {
        let spans: Vec<Span> = counts
            .sites()
            .into_iter()
            .map(|(contig, position)| Span {
                contig,
                start: position,
                end: position,
            })
            .collect();
        validate_contigs(&map, &spans, path)?;
    }
    let spans: Vec<Span> = modeled.records.iter().map(|r| r.span.clone()).collect();
    validate_contigs(&map, &spans, &segments)?;

    // `writeModeledSegmentsPlot`: an input that was not given is the word `null` on the line.
    let or_null = |path: &Option<String>| {
        path.as_deref()
            .map_or_else(|| "null".to_string(), canonical_path)
    };
    let mut args = vec![
        format!("--sample_name={}", modeled.metadata.sample),
        format!("--denoised_copy_ratios_file={}", or_null(&denoised)),
        format!("--allelic_counts_file={}", or_null(&allelic)),
        format!("--modeled_segments_file={}", canonical_path(&segments)),
    ];
    args.extend(contig_arguments(&map));
    args.extend([
        format!(
            "--maximum_copy_ratio={}",
            double_argument(parser, "maximum-copy-ratio", DEFAULT_MAXIMUM_COPY_RATIO)
        ),
        format!(
            "--point_size_copy_ratio={}",
            double_argument(
                parser,
                "point-size-copy-ratio",
                DEFAULT_POINT_SIZE_COPY_RATIO
            )
        ),
        format!(
            "--point_size_allele_fraction={}",
            double_argument(
                parser,
                "point-size-allele-fraction",
                DEFAULT_POINT_SIZE_ALLELE_FRACTION
            )
        ),
        format!(
            "--output_file={}",
            canonical_path(&format!("{output}/{prefix}.modeled.png"))
        ),
    ]);
    run_r_scripts(
        &[R_BOOTSTRAP, CNV_PLOTTING_LIBRARY, PLOT_MODELED_SEGMENTS],
        &args,
        PlotRole::Output,
    )?;
    Ok(None)
}

/// `DetermineGermlineContigPloidy`: `doWork`. The ploidy model is native, so `onStartup`'s import
/// of gcnvkernel has nothing to check (docs/gcnv-native.md).
pub fn determine_germline_contig_ploidy(parser: &Parser) -> Outcome {
    gcnv::ploidy(parser)
}

#[path = "runners_gcnv.rs"]
mod gcnv;

/// `GermlineCNVCaller`: `onStartup`'s import, then `doWork`.
pub fn germline_cnv_caller(parser: &Parser) -> Outcome {
    check_python_packages(&["gcnvkernel"])?;
    gcnv::caller(parser)
}

/// `NVScoreVariants.onStartup`.
pub fn nv_score_variants(parser: &Parser) -> Outcome {
    use gatk_tools::nv_score_variants as nv;
    // Without the two weights files there is nothing to score with, and the suite above pins what
    // the reference does without its interpreter.
    let Some(weights_directory) = nv::weights_directory() else {
        return Err(import_stop("scorevariants"));
    };
    // `doWork`.
    let read_tensor = scalar(parser, "tensor-type").as_deref() == Some("read_tensor");
    let input = argument(parser, "input");
    if !read_tensor && input.is_some() {
        return Err(Thrown::user(
            "Bad input: --input should only be specified when running with --tensor-type read_tensor",
        ));
    }
    if read_tensor && input.is_none() {
        return Err(Thrown::user(
            "Bad input: Need to specify a BAM file via --input when running with --tensor-type \
             read_tensor",
        ));
    }
    let arguments = nv::Arguments {
        output: require(parser, "output"),
        variant: require(parser, "variant"),
        reference: require(parser, "reference"),
        input,
        read_tensor,
        batch_size: scalar(parser, "batch-size").map_or(64, |size| size.parse().unwrap_or(64)),
        tmp_file: argument(parser, "tmp-file"),
        accelerator: scalar(parser, "accelerator").unwrap_or_else(|| "auto".to_string()),
        weights_directory,
    };
    match nv::run(&arguments) {
        Ok(()) => Ok(Some("0".to_string())),
        // `logger.error`, and the exit value is what `doWork` returns.
        Err(nv::Stop::Python(why)) => {
            eprintln!("Error running NVScoreVariants Python command: {why}");
            Ok(Some("1".to_string()))
        }
        Err(nv::Stop::Crash(why)) => {
            eprintln!("Error running NVScoreVariants Python command: {why}");
            Ok(Some("139".to_string()))
        }
        Err(nv::Stop::Limitation(why)) => Err(Thrown::non_user(
            PORT_LIMITATION,
            format!("{why}. This message is the port's own and not GATK's."),
        )),
    }
}

/// `new SimpleIntervalCollection(<shard>/interval_list.tsv)`, for its dictionary.
fn shard_dictionary(shard: &str) -> Result<Vec<SequenceRecord>, Thrown> {
    tables::read_interval_collection(&format!("{shard}/interval_list.tsv"))
}

/// `PostprocessGermlineCNVCalls.getBestAvailableSequenceDictionary`.
fn shards_dictionary(parser: &Parser) -> Result<SamHeader, Thrown> {
    let calls: Vec<Vec<SequenceRecord>> = arguments(parser, "calls-shard-path")
        .iter()
        .map(|shard| shard_dictionary(shard))
        .collect::<Result<_, _>>()?;
    let models: Vec<Vec<SequenceRecord>> = arguments(parser, "model-shard-path")
        .iter()
        .map(|shard| shard_dictionary(shard))
        .collect::<Result<_, _>>()?;
    let first = calls.first().cloned().unwrap_or_default();
    if calls.iter().any(|dictionary| *dictionary != first) {
        return Err(illegal(
            "The SAM sequence dictionary is not the same for all of the call shards.",
        ));
    }
    if models.iter().any(|dictionary| *dictionary != first) {
        return Err(illegal(
            "The SAM sequence dictionary is either not the same for all of the model shards, or \
             is different from the SAM sequence dictionary of calls shards.",
        ));
    }
    Ok(SamHeader {
        sequences: first,
        ..SamHeader::default()
    })
}

/// `PostprocessGermlineCNVCalls.onStartup`: `GATKTool`'s, and then the import.
pub fn postprocess_germline_cnv_calls(parser: &Parser) -> Outcome {
    // `loadMasterSequenceDictionary`, `initializeReference`, `initializeReads`.
    let master = master_dictionary(parser)?;
    let reference = reference_dictionary(parser)?;
    let reads = unread_reads_dictionary(parser)?;

    // `initializeIntervals`, where this tool's own override answers before any other source.
    if !arguments(parser, "intervals").is_empty()
        || !arguments(parser, "exclude-intervals").is_empty()
    {
        let best = match &master {
            Some(master) => master.clone(),
            None => shards_dictionary(parser)?,
        };
        interval_arguments(parser, &best)?;
    }

    validate_dictionaries(
        parser,
        [master.as_ref(), reference.as_ref(), reads.as_ref()],
        &[],
        None,
    )?;
    if !flag(parser, "disable-sequence-dictionary-validation") {
        // The feature dictionaries are compared with the best available one, asked for even
        // where this tool has no features, which is what reads the shards on every run.
        if master.is_none() {
            shards_dictionary(parser)?;
        }
    }

    crate::runners::output_filter_has_intervals(parser)?;
    check_python_packages(&["gcnvkernel"])?;
    let dictionary = match master {
        Some(master) => master.sequences,
        None => shards_dictionary(parser)?.sequences,
    };
    postprocess::run(parser, &dictionary)
}

#[path = "runners_postprocess_gcnv.rs"]
mod postprocess;

/// `new HDF5File(file, READ_ONLY)`, reported as each reader of the file reports it.
fn open_hdf5(path: &str, reading: &str) -> Result<Hdf5Reader, Thrown> {
    let bytes = std::fs::read(path).unwrap_or_default();
    let absolute = java_absolute_path(path);
    Hdf5Reader::open(bytes).ok_or_else(|| {
        hdf5_refusal(
            path,
            reading,
            &format!("exception when opening '{absolute}' with READ_ONLY mode: Not an HDF5 file"),
        )
    })
}

/// A `HDF5LibException` as `readLabel` and the others wrap it.
fn hdf5_refusal(path: &str, reading: &str, what: &str) -> Thrown {
    Thrown::non_user(
        GATK_EXCEPTION,
        format!(
            "Exception encountered during reading of {reading} from {}: \
             org.broadinstitute.hdf5.HDF5LibException: {what}",
            java_absolute_path(path)
        ),
    )
}

/// `HDF5File`'s refusal of a dataset that is not there, which names the path as it was given.
fn hdf5_no_dataset(path: &str, reading: &str, dataset: &str) -> Thrown {
    hdf5_refusal(
        path,
        reading,
        &format!(
            "exception when reading from data-set '{dataset}' in file '{path}': Object not found"
        ),
    )
}

/// `LabeledVariantAnnotationsData.readAnnotationNames`.
fn read_annotation_names(path: &str) -> Result<Vec<String>, Thrown> {
    let reader = open_hdf5(path, "annotation names")?;
    reader
        .strings("/annotations/names")
        .ok_or_else(|| hdf5_no_dataset(path, "annotation names", "/annotations/names"))
}

/// `LabeledVariantAnnotationsData.readAnnotations`: `HDF5Utils.readChunkedDoubleMatrix`.
fn read_annotation_rows(path: &str) -> Result<Vec<Vec<f64>>, Thrown> {
    let reader = open_hdf5(path, "annotations")?;
    let refuse = || hdf5_no_dataset(path, "annotations", "/annotations");
    let scalar = |name: &str| -> Result<usize, Thrown> {
        let (_, values) = reader
            .doubles(&format!("/annotations/{name}"))
            .ok_or_else(refuse)?;
        values.first().map(|v| *v as usize).ok_or_else(refuse)
    };
    let (chunks, columns) = (scalar("num_chunks")?, scalar("num_columns")?);
    let mut rows = Vec::new();
    for chunk in 0..chunks {
        let (_, values) = reader
            .doubles(&format!("/annotations/chunk_{chunk}"))
            .ok_or_else(refuse)?;
        rows.extend(values.chunks(columns.max(1)).map(<[f64]>::to_vec));
    }
    Ok(rows)
}

/// `LabeledVariantAnnotationsData.readLabel`.
fn read_label(path: &str, label: &str) -> Result<Vec<bool>, Thrown> {
    let reading = format!("label {label}");
    let reader = open_hdf5(path, &reading)?;
    let (_, values) = reader
        .doubles(&format!("/labels/{label}"))
        .ok_or_else(|| hdf5_no_dataset(path, &reading, &format!("/labels/{label}")))?;
    Ok(values.iter().map(|value| *value == 1.0).collect())
}

/// `TrainVariantAnnotationsModel.readAndValidateAnnotations`, for the one refusal it can make.
fn validate_annotations(
    names: &[String],
    rows: &[&Vec<f64>],
    prefix_with_tag: &str,
) -> Result<(), Thrown> {
    if names.is_empty() {
        return Err(illegal("Number of annotation names must be positive."));
    }
    if rows.is_empty() {
        return Err(illegal("Number of data points must be positive."));
    }
    if names.len() != rows[0].len() {
        return Err(illegal(
            "Number of annotation names must match the number of features in the annotation data.",
        ));
    }
    let missing: Vec<&str> = (0..names.len())
        .filter(|column| rows.iter().all(|row| row[*column].is_nan()))
        .map(|column| names[column].as_str())
        .collect();
    if !missing.is_empty() {
        return Err(bad_input(format!(
            "All values of the following annotations are missing in the training data for the \
             {prefix_with_tag} model: [{}]. Consider repeating the extraction step without \
             specifying these annotations. ",
            missing.join(", ")
        )));
    }
    Ok(())
}

/// `LabeledVariantAnnotationsData.subsetAnnotationsToTemporaryFile`'s three checks and its subset.
fn subset<'a>(
    names: &[String],
    rows: &'a [Vec<f64>],
    keep: &[bool],
) -> Result<Vec<&'a Vec<f64>>, Thrown> {
    if names.is_empty() {
        return Err(illegal("Number of annotation names must be positive."));
    }
    if rows.is_empty() {
        return Err(illegal(
            "Number of annotation data points must be positive.",
        ));
    }
    if names.len() != rows[0].len() {
        return Err(illegal(
            "Number of annotation names must match number of features in annotation data.",
        ));
    }
    Ok(rows
        .iter()
        .zip(keep)
        .filter(|(_, keep)| **keep)
        .map(|(row, _)| row)
        .collect())
}

/// The `--mode` and `--model-backend` constant names, as the parser leaves them.
fn modes_of(parser: &Parser) -> Vec<String> {
    let listed = arguments(parser, "mode");
    if !listed.is_empty() {
        return listed;
    }
    match scalar(parser, "mode") {
        Some(value) => value
            .trim_matches(|c| c == '[' || c == ']')
            .split(", ")
            .map(str::to_string)
            .collect(),
        None => vec!["SNP".to_string(), "INDEL".to_string()],
    }
}

fn backend_of(parser: &Parser) -> String {
    scalar(parser, "model-backend").unwrap_or_else(|| "PYTHON_IFOREST".to_string())
}

/// `TrainVariantAnnotationsModel.doWork`.
pub fn train_variant_annotations_model(parser: &Parser) -> Outcome {
    let annotations = require(parser, "annotations-hdf5");
    let prefix = require(parser, "output");
    let unlabeled = argument(parser, "unlabeled-annotations-hdf5");
    let script = argument(parser, "python-script");
    let hyperparameters = argument(parser, "hyperparameters-json");
    let backend = backend_of(parser);
    // `java.io.tmpdir`, which the script's name in the scorer is under.
    let tmp_dir = java_tmp_dir(parser);
    let script_name = scorer_pickle::script_name(&tmp_dir);

    // `validateArgumentsAndSetModes`.
    can_read_file(Some(&annotations))?;
    if let Some(unlabeled) = &unlabeled {
        can_read_file(Some(unlabeled))?;
        if read_annotation_names(&annotations)? != read_annotation_names(unlabeled)? {
            return Err(illegal(
                "Annotation names must be identical for positive and unlabeled annotations.",
            ));
        }
    }
    let script_given = |name: &str| -> Result<(), Thrown> {
        if script.is_some() {
            return Err(illegal(format!(
                "Python script should not be provided when using {name} backend."
            )));
        }
        Ok(())
    };
    match backend.as_str() {
        "JAVA_BGMM" => {
            script_given("JAVA_BGMM")?;
            can_read_file(hyperparameters.as_deref())?;
        }
        "PYTHON_SCRIPT" => {
            if hyperparameters.is_none() {
                return Err(illegal(
                    "Hyperparameters JSON must be provided when using PYTHON_SCRIPT backend.",
                ));
            }
            can_read_file(script.as_deref())?;
            can_read_file(hyperparameters.as_deref())?;
        }
        _ => {
            script_given("PYTHON_IFOREST")?;
            if hyperparameters.is_some() {
                can_read_file(hyperparameters.as_deref())?;
            }
            check_isolation_forest_packages()?;
        }
    }

    // `doModelingWorkForVariantType`, SNP before INDEL whatever `--mode` says. The first model
    // needs what is missing, so the first type with training sites is where this ends.
    let modes = modes_of(parser);
    for (kind, is_snp_model) in [("SNP", true), ("INDEL", false)] {
        if !modes.iter().any(|mode| mode == kind) {
            continue;
        }
        let names = read_annotation_names(&annotations)?;
        let rows = read_annotation_rows(&annotations)?;
        let is_training = read_label(&annotations, extract::TRAINING_LABEL)?;
        let is_calibration = read_label(&annotations, extract::CALIBRATION_LABEL)?;
        let is_snp = read_label(&annotations, extract::SNP_LABEL)?;
        let keep: Vec<bool> = is_training
            .iter()
            .zip(&is_snp)
            .map(|(training, snp)| *training && (*snp == is_snp_model))
            .collect();
        if !keep.iter().any(|keep| *keep) {
            return Err(bad_input(format!(
                "Attempted to train {kind} model, but no suitable training sites were found in \
                 the provided annotations."
            )));
        }
        let training = subset(&names, &rows, &keep)?;
        let tagged = format!("{prefix}.{}", kind.to_lowercase());
        let mut unlabeled_rows = None;
        if let Some(unlabeled) = &unlabeled {
            let all = read_annotation_rows(unlabeled)?;
            let unlabeled_snp = read_label(unlabeled, extract::SNP_LABEL)?;
            let keep: Vec<bool> = unlabeled_snp
                .iter()
                .map(|snp| *snp == is_snp_model)
                .collect();
            if !keep.iter().any(|keep| *keep) {
                return Err(bad_input(format!(
                    "Attempted to train {kind} model, but no suitable unlabeled sites were found \
                     in the provided annotations."
                )));
            }
            let kept = subset(&names, &all, &keep)?
                .into_iter()
                .cloned()
                .collect::<Vec<_>>();
            unlabeled_rows = Some(kept);
        }
        // `trainAndSerializeModel`.
        validate_annotations(&names, &training, &tagged)?;
        if let Some(rows) = &unlabeled_rows {
            validate_annotations(&names, &rows.iter().collect::<Vec<_>>(), &tagged)?;
        }
        if backend == "JAVA_BGMM" {
            return Err(Thrown::non_user(NOT_IMPLEMENTED, BGMM_NOT_IMPLEMENTED));
        }
        if backend == "PYTHON_SCRIPT" {
            let script = script.as_deref().unwrap_or_default();
            let training_file = subset_file(&tmp_dir, &names, &training)?;
            let unlabeled_file = match &unlabeled_rows {
                Some(rows) => Some(subset_file(
                    &tmp_dir,
                    &names,
                    &rows.iter().collect::<Vec<_>>(),
                )?),
                None => None,
            };
            // `PythonVariantAnnotationsModel.trainAndSerialize`.
            let mut args = vec![
                format!("--annotations_file={}", canonical_path(&training_file.0)),
                format!(
                    "--hyperparameters_json_file={}",
                    canonical_path(hyperparameters.as_deref().unwrap_or_default())
                ),
                format!("--output_prefix={tagged}"),
            ];
            if let Some(file) = &unlabeled_file {
                args.push(format!(
                    "--unlabeled_annotations_file={}",
                    canonical_path(&file.0)
                ));
            }
            run_python_script(script, &args)?;
            // `score`, with the scorer the script was to write.
            let scorer = format!("{tagged}.scorer.pkl");
            let score = |annotations: &str, suffix: &str| {
                python_score(script, annotations, &scorer, &format!("{tagged}{suffix}"))
            };
            score(&training_file.0, ".trainingScores.hdf5")?;
            let keep_calibration: Vec<bool> = is_calibration
                .iter()
                .zip(&is_snp)
                .map(|(calibration, snp)| *calibration && (*snp == is_snp_model))
                .collect();
            if keep_calibration.iter().any(|keep| *keep) {
                let calibration = subset(&names, &rows, &keep_calibration)?;
                let file = subset_file(&tmp_dir, &names, &calibration)?;
                score(&file.0, ".calibrationScores.hdf5")?;
            }
            if let Some(file) = &unlabeled_file {
                score(&file.0, ".unlabeledScores.hdf5")?;
            }
            continue;
        }
        if unlabeled.is_some() {
            // The script has no such argument: the reference ends in `argparse`'s exit status 2.
            return Err(port_limit(
                "Handing --unlabeled-annotations-hdf5 to the default script, which rejects it,",
            ));
        }
        let keep_calibration: Vec<bool> = is_calibration
            .iter()
            .zip(&is_snp)
            .map(|(calibration, snp)| *calibration && (*snp == is_snp_model))
            .collect();
        let calibration = if keep_calibration.iter().any(|keep| *keep) {
            Some(subset(&names, &rows, &keep_calibration)?)
        } else {
            None
        };
        train_isolation_forest(
            &names,
            &training,
            calibration.as_deref(),
            hyperparameters.as_deref(),
            &tagged,
            &script_name,
        )?;
    }
    Ok(None)
}

/// What `isolation-forest.py` writes for one variant type, and the scores `score` then has it write.
fn train_isolation_forest(
    names: &[String],
    training: &[&Vec<f64>],
    calibration: Option<&[&Vec<f64>]>,
    hyperparameters: Option<&str>,
    tagged: &str,
    script_name: &str,
) -> Result<(), Thrown> {
    let json = match hyperparameters {
        Some(path) => std::fs::read_to_string(path).map_err(port_limit)?,
        None => "{\"random_state\": 0}".to_string(),
    };
    let hyperparameters = Hyperparameters::from_json(&json).map_err(port_limit)?;
    let owned = |rows: &[&Vec<f64>]| rows.iter().map(|row| (*row).clone()).collect::<Vec<_>>();
    let training = owned(training);
    let forest = isolation_forest::fit(names, &training, &hyperparameters).map_err(port_limit)?;
    write_file(
        &format!("{tagged}.scorer.pkl"),
        &scorer_pickle::write(&forest, script_name),
    )?;
    let scorer = forest.scorer();
    let scores = isolation_forest::score_samples(&scorer, names, &training).map_err(port_limit)?;
    write_file(
        &format!("{tagged}.trainingScores.hdf5"),
        &h5py_scores::write(&scores),
    )?;
    if let Some(calibration) = calibration {
        let scores = isolation_forest::score_samples(&scorer, names, &owned(calibration))
            .map_err(port_limit)?;
        write_file(
            &format!("{tagged}.calibrationScores.hdf5"),
            &h5py_scores::write(&scores),
        )?;
    }
    Ok(())
}

/// `ScoreVariantAnnotations.readCalibrationScoresAndCreateConverter`, up to the distribution.
fn calibration_scores(prefix: &str, tag: &str) -> Result<Option<Vec<f64>>, Thrown> {
    let path = format!("{prefix}.{tag}.calibrationScores.hdf5");
    if std::fs::File::open(&path).is_err() {
        return Ok(None);
    }
    let reader = open_hdf5(&path, "scores")?;
    let (_, scores) = reader
        .doubles("/data/scores")
        .ok_or_else(|| hdf5_no_dataset(&path, "scores", "/data/scores"))?;
    if !scores.iter().all(|score| score.is_finite()) {
        return Err(illegal("Calibration scores must all be finite."));
    }
    Ok(Some(scores))
}

/// `scoreVariantTypeAndSetElementsOfAllScores`, whose script reads the scorer only here.
fn score_variant_type(
    model_prefix: &str,
    tag: &str,
    names: &[String],
    rows: &[Vec<f64>],
    is_type: &[bool],
    scores: &mut [f64],
    python: Option<(&str, &str)>,
) -> Result<(), Thrown> {
    if !is_type.iter().any(|is_type| *is_type) {
        return Ok(());
    }
    let path = format!("{model_prefix}.{tag}.scorer.pkl");
    let scored = match python {
        Some((script, tmp_dir)) => {
            let kept = subset(names, rows, is_type)?;
            let annotations = subset_file(tmp_dir, names, &kept)?;
            let output = TempFile::new(tmp_dir, "temp", ".scores.hdf5")?;
            python_score(script, &annotations.0, &path, &output.0)?;
            // `VariantAnnotationsScorer.readScores`.
            let reader = open_hdf5(&output.0, "scores")?;
            reader
                .doubles("/data/scores")
                .ok_or_else(|| hdf5_no_dataset(&output.0, "scores", "/data/scores"))?
                .1
        }
        None => isolation_forest_scores(&path, names, rows, is_type)?,
    };
    let mut next = scored.into_iter();
    for (score, _) in scores.iter_mut().zip(is_type).filter(|(_, keep)| **keep) {
        *score = next.next().unwrap_or(f64::NAN);
    }
    Ok(())
}

/// The default script's scores of one variant type, from the scorer it pickled.
fn isolation_forest_scores(
    path: &str,
    names: &[String],
    rows: &[Vec<f64>],
    is_type: &[bool],
) -> Result<Vec<f64>, Thrown> {
    let bytes = std::fs::read(path).map_err(port_limit)?;
    let scorer = scorer_pickle::read(&bytes).ok_or_else(|| {
        port_limit(format!(
            "Loading {path}, which the default script at scikit-learn 1.3.2 did not write,"
        ))
    })?;
    let kept: Vec<Vec<f64>> = subset(names, rows, is_type)?.into_iter().cloned().collect();
    // The script raises these, and `executeScriptAndGetOutput` refuses its status 1. shortcut: the
    // message carries the error but not the script's command line or traceback, which a refusal's
    // first line, all the comparison reads, does not show; upgrade if a caller parses it.
    isolation_forest::score_samples(&scorer, names, &kept).map_err(|error| {
        Thrown::non_user(
            PYTHON_SCRIPT_EXCEPTION,
            format!("\npython exited with 1\nStdout: \nStderr: {error}"),
        )
    })
}

/// `String.format(doubleFormat, x)`, for the formats whose rules the port carries.
fn format_score(format: &str, value: f64) -> Result<String, Thrown> {
    let places = format
        .strip_prefix("%.")
        .and_then(|rest| rest.strip_suffix('f'))
        .and_then(|digits| digits.parse::<usize>().ok())
        .ok_or_else(|| port_limit(format!("--double-format {format}")))?;
    Ok(if value.is_nan() {
        "NaN".to_string()
    } else if value.is_infinite() {
        (if value > 0.0 { "Infinity" } else { "-Infinity" }).to_string()
    } else {
        gatk_engine::java_format::format_decimals(value, places)
    })
}

/// `VariantContextBuilder.attribute`, which replaces.
fn set_attribute(
    record: &mut htsjdk_vcf::variant::VariantContext,
    key: &str,
    value: htsjdk_vcf::variant::Value,
) {
    match record.attributes.iter_mut().find(|(name, _)| name == key) {
        Some(existing) => existing.1 = value,
        None => record.attributes.push((key.to_string(), value)),
    }
}

/// `ScoreVariantAnnotations.constructVCFHeader`, over the input's lines.
fn scored_header(
    parser: &Parser,
    input: &htsjdk_vcf::header::VcfHeader,
    sorted_labels: &[String],
    keys: &ScoreKeys,
) -> htsjdk_vcf::header::VcfHeader {
    use htsjdk_vcf::header::{Cardinality, HeaderLine, LineType};
    let info = |id: &str, number: Cardinality, line_type: LineType, description: String| {
        HeaderLine::Compound {
            key: "INFO".to_string(),
            id: id.to_string(),
            number,
            line_type,
            description,
            extra: Vec::new(),
        }
    };
    let mut lines = input.lines.clone();
    lines.push(info(
        &keys.score,
        Cardinality::Fixed(1),
        LineType::Float,
        "Score according to the model applied by ScoreVariantAnnotations".to_string(),
    ));
    lines.push(info(
        &keys.calibration,
        Cardinality::Fixed(1),
        LineType::Float,
        format!(
            "Calibration sensitivity corresponding to the value of {}",
            keys.score
        ),
    ));
    lines.push(HeaderLine::Filter {
        id: keys.filter.clone(),
        description: "Low score (corresponding to high calibration sensitivity)".to_string(),
    });
    if let Some(snp) = &keys.snp {
        lines.push(info(
            snp,
            Cardinality::Fixed(0),
            LineType::Flag,
            "This site was considered a SNP during filtering".to_string(),
        ));
    }
    for label in sorted_labels {
        lines.push(info(
            label,
            Cardinality::Fixed(0),
            LineType::Flag,
            format!("This site was labeled as {label} according to resources"),
        ));
    }
    lines.extend(default_tool_vcf_header_lines(
        parser,
        "ScoreVariantAnnotations",
    ));
    htsjdk_vcf::header::VcfHeader {
        lines,
        samples: input.samples.clone(),
    }
}

/// The four names the score's INFO keys and filter go under. A `null` value is the reference's
/// `null`, which only `--snp-key` may be.
struct ScoreKeys {
    snp: Option<String>,
    score: String,
    calibration: String,
    filter: String,
}

impl ScoreKeys {
    /// The names as `new VCFInfoHeaderLine` and `new VCFFilterHeaderLine` take them, in
    /// `constructVCFHeader`'s order, each refusing a `null`.
    fn of(parser: &Parser) -> Result<ScoreKeys, Thrown> {
        let score = argument(parser, "score-key").ok_or_else(|| {
            illegal(
                "Invalid VCFCompoundHeaderLine: key=INFO name=null type=Float desc=Score according \
                 to the model applied by ScoreVariantAnnotations lineType=INFO",
            )
        })?;
        let calibration = argument(parser, "calibration-sensitivity-key").ok_or_else(|| {
            illegal(format!(
                "Invalid VCFCompoundHeaderLine: key=INFO name=null type=Float desc=Calibration \
                 sensitivity corresponding to the value of {score} lineType=INFO"
            ))
        })?;
        let filter = argument(parser, "low-score-filter-name")
            .ok_or_else(|| illegal("Invalid VCFSimpleHeaderLine: key=FILTER name=null"))?;
        Ok(ScoreKeys {
            snp: argument(parser, "snp-key"),
            score,
            calibration,
            filter,
        })
    }
}

/// What a record's scores are written from, and how far through them the pass is.
#[derive(Clone)]
struct Rescorer<'a> {
    start: &'a LabelledStart,
    keys: &'a ScoreKeys,
    double_format: &'a str,
    /// Per datum, in the first pass's order: its score, and whether it is a SNP.
    scores: &'a [f64],
    is_snp: &'a [bool],
    labels: &'a [(String, Vec<bool>)],
    /// The first datum not yet written.
    next: usize,
    /// The sensitivity a score converts to and the threshold on it, of SNPs and of indels.
    snp: (&'a Option<EmpiricalDistribution>, Option<f64>),
    indel: (&'a Option<EmpiricalDistribution>, Option<f64>),
}

/// The first pass over one record: the rows of its alleles that are extracted.
fn extract_rows(
    variant: &htsjdk_vcf::variant::VariantContext,
    start: &LabelledStart,
    resources: &mut [Resource],
    rows: &mut Columns,
) -> Result<(), Thrown> {
    let record = reduced(variant, &start.names);
    for found in metadata(variant, &record, resources, &start.arguments, true)? {
        let row = datum(
            variant,
            &record,
            &found,
            &start.names,
            start.allele_specific,
        );
        rows.push(row?);
    }
    Ok(())
}

/// `ScoreVariantAnnotations`.
pub fn score_variant_annotations(parser: &Parser) -> Outcome {
    let tool = "ScoreVariantAnnotations";
    let prefix = require(parser, "output");
    // Each pass is a reading of the file. A refusal in the first leaves nothing behind, and the
    // tool then reads the whole file and refuses in its own order.
    let columns = |start: &LabelledStart| {
        let omit = flag(parser, "omit-alleles-in-hdf5");
        Columns::new(&start.sorted_labels, start.allele_specific, omit)
    };
    let first_pass = || {
        let input = StreamedVariants::open(parser, tool, Calls::Skipped)?;
        drop(variant_output_filter(parser, input.walker.intervals.as_deref()).ok()?);
        let mut opened = open_resources(parser, tool).ok()?;
        let header = &input.file.header;
        let start = labelled_walker_start(parser, &prefix, &header.lines, &opened).ok()?;
        let mut resources = looked_up(&mut opened, &start.arguments);
        let mut extracted = columns(&start);
        input.each(|record| extract_rows(&record, &start, &mut resources, &mut extracted).ok())?;
        Some((input.file.header, start, extracted))
    };
    if let Some((header, start, extracted)) = first_pass() {
        return score_annotations(
            parser,
            &header,
            &start,
            || Ok(extracted),
            |header, rescorer| {
                let input = StreamedVariants::open(parser, tool, Calls::Copied);
                let streamed = input.and_then(|input| {
                    let mut rescorer = rescorer.clone();
                    let (output, header) = (&start.vcf_path, header.clone());
                    let of = |record| rescorer.of(record).ok().map(Some);
                    let writer = write_streamed(parser, &input, output, false, header, of)?;
                    put_in_place(parser, writer)
                });
                if let Some(written) = streamed {
                    return written;
                }
                let whole = WholeVariants::read(parser, tool)?;
                whole.write_rescored(parser, &start.vcf_path, header, rescorer)
            },
        );
    }
    let whole = WholeVariants::read(parser, tool)?;
    let mut opened = open_resources(parser, tool)?;
    let start = labelled_walker_start(parser, &prefix, &whole.file.header.lines, &opened)?;
    score_annotations(
        parser,
        &whole.file.header,
        &start,
        || {
            let mut resources = looked_up(&mut opened, &start.arguments);
            let mut extracted = columns(&start);
            for record in whole.traversed()? {
                extract_rows(record, &start, &mut resources, &mut extracted)?;
            }
            Ok(extracted)
        },
        |header, rescorer| whole.write_rescored(parser, &start.vcf_path, header, rescorer),
    )
}

/// The callset held whole, for an input or intervals that cannot be read one record at a time.
struct WholeVariants {
    walker: VariantWalkerStart,
    file: htsjdk_vcf::reader::VcfFile,
}

impl WholeVariants {
    fn read(parser: &Parser, tool: &str) -> Result<WholeVariants, Thrown> {
        let walker = variant_walker_startup(parser, tool)?;
        drop(variant_output_filter(parser, walker.intervals.as_deref())?);
        let file = driving_vcf(&walker.input, &walker.text, walker.intervals.as_deref())?;
        Ok(WholeVariants { walker, file })
    }

    fn traversed(&self) -> Result<Vec<&htsjdk_vcf::variant::VariantContext>, Thrown> {
        let intervals = self.walker.intervals.as_deref();
        variants_in_traversal(&self.file.records, intervals, &self.walker.input)
    }

    fn write_rescored(
        &self,
        parser: &Parser,
        output: &str,
        mut header: htsjdk_vcf::VcfHeader,
        mut rescorer: Rescorer,
    ) -> Result<(), Thrown> {
        let intervals = self.walker.intervals.as_deref();
        let keep = variant_output_filter(parser, intervals)?;
        let mut written = Vec::new();
        for record in self.traversed()? {
            // `IntervalFilteringVcfWriter` drops a record at the writer; the scores file holds it.
            written.extend(Some(rescorer.of(record.clone())?).filter(&keep));
        }
        apply_sites_only(parser, &mut header, &mut written);
        let text = write_vcf_honouring_lenient(parser, &header, &written)?;
        write_variant_output(parser, output, &text)
    }
}

impl Rescorer<'_> {
    /// The second pass over one record: `writeExtractedVariantToVCF`, and a record nothing was
    /// extracted from as it was read.
    fn of(
        &mut self,
        mut out: htsjdk_vcf::variant::VariantContext,
    ) -> Result<htsjdk_vcf::variant::VariantContext, Thrown> {
        use htsjdk_vcf::variant::Value;
        // What is extracted does not depend on the resources, and what they said is in the labels.
        let arguments = &self.start.arguments;
        let found = metadata(&out, &site(&out), &mut [], arguments, true)?;
        if found.is_empty() {
            return Ok(out);
        }
        let own = self.next..(self.next + found.len()).min(self.scores.len());
        self.next = own.end;
        for (label, rows) in self.labels {
            if rows[own.clone()].contains(&true) {
                set_attribute(&mut out, label, Value::Bool(true));
            }
        }
        let (own_scores, own_snp) = (&self.scores[own.clone()], &self.is_snp[own]);
        // `Collections.max` and `indexOf` over boxed doubles, where `NaN` is the greatest.
        let score = own_scores
            .iter()
            .copied()
            .fold(f64::NEG_INFINITY, |best, x| {
                if x.is_nan() || (!best.is_nan() && x > best) {
                    x
                } else {
                    best
                }
            });
        let index = own_scores
            .iter()
            .position(|x| x.to_bits() == score.to_bits())
            .unwrap_or(0);
        let snp_max = own_snp.get(index).copied().unwrap_or(false);
        set_attribute(
            &mut out,
            &self.keys.score,
            Value::Str(format_score(self.double_format, score)?),
        );
        if let Some(key) = &self.keys.snp {
            set_attribute(&mut out, key, Value::Bool(snp_max));
        }
        let (converter, threshold) = if snp_max { self.snp } else { self.indel };
        if let Some(converter) = converter {
            let sensitivity = 1.0 - converter.cumulative_probability(score);
            set_attribute(
                &mut out,
                &self.keys.calibration,
                Value::Str(format_score(self.double_format, sensitivity)?),
            );
            if threshold.is_some_and(|threshold| sensitivity >= threshold) {
                let filters = out.filters.get_or_insert_with(Vec::new);
                if !filters.contains(&self.keys.filter) {
                    filters.push(self.keys.filter.clone());
                }
            }
        }
        Ok(out)
    }
}

/// The tool around its two passes: `first` gives the rows of every extracted record, and `second`
/// writes the callset.
fn score_annotations(
    parser: &Parser,
    input_header: &htsjdk_vcf::VcfHeader,
    start: &LabelledStart,
    first: impl FnOnce() -> Result<Columns, Thrown>,
    second: impl FnOnce(htsjdk_vcf::VcfHeader, Rescorer) -> Result<(), Thrown>,
) -> Outcome {
    let LabelledStart {
        annotations_path,
        vcf_path,
        arguments: walker_arguments,
        names,
        sorted_labels,
        ..
    } = start;
    let prefix = require(parser, "output");

    // `createVCFWriter` opens the file, and `writeHeader` leaves its bytes in the writer's buffer.
    write_file(vcf_path, b"")?;
    let keys = ScoreKeys::of(parser)?;
    let header = scored_header(parser, input_header, sorted_labels, &keys);

    // `afterOnTraversalStart`, whose other three `Utils.nonNull` the header has answered.
    if argument(parser, "double-format").is_none() {
        return Err(illegal("Null object is not allowed here."));
    }
    let backend = backend_of(parser);
    let script = argument(parser, "python-script");
    let model_prefix = require(parser, "model-prefix");
    let readable = |suffix: String| std::fs::File::open(format!("{model_prefix}{suffix}")).is_ok();
    let (snp_scorer, indel_scorer);
    match backend.as_str() {
        "JAVA_BGMM" => {
            if script.is_some() {
                return Err(illegal(
                    "Python script should not be provided when using JAVA_BGMM backend.",
                ));
            }
            // `deserializeScorerFromSerFiles`, SNP first; `deserialize` is the missing module.
            if readable(".snp.bgmmScorer.ser".to_string())
                || readable(".indel.bgmmScorer.ser".to_string())
            {
                return Err(Thrown::non_user(NOT_IMPLEMENTED, BGMM_NOT_IMPLEMENTED));
            }
            snp_scorer = false;
            indel_scorer = false;
        }
        "PYTHON_SCRIPT" => {
            can_read_file(script.as_deref())?;
            snp_scorer = readable(".snp.scorer.pkl".to_string());
            indel_scorer = readable(".indel.scorer.pkl".to_string());
        }
        _ => {
            if script.is_some() {
                return Err(illegal(
                    "Python script should not be provided when using PYTHON_IFOREST backend.",
                ));
            }
            check_isolation_forest_packages()?;
            snp_scorer = readable(".snp.scorer.pkl".to_string());
            indel_scorer = readable(".indel.scorer.pkl".to_string());
        }
    }
    if !snp_scorer && !indel_scorer {
        return Err(bad_input(format!(
            "At least one serialized scorer must be present in the model files with the prefix \
             {model_prefix}."
        )));
    }
    let wants = |kind: extract::VariantType| walker_arguments.modes.contains(&kind);
    if wants(extract::VariantType::Snp) && !snp_scorer {
        return Err(bad_input(
            "SNPs were indicated for extraction via the mode argument, but no serialized SNP \
             scorer was available in the model files with the prefix."
                .to_string(),
        ));
    }
    if wants(extract::VariantType::Indel) && !indel_scorer {
        return Err(bad_input(
            "INDELs were indicated for extraction via the mode argument, but no serialized INDEL \
             scorer was available in the model files with the prefix."
                .to_string(),
        ));
    }
    let snp_calibration = calibration_scores(&model_prefix, "snp")?;
    let indel_calibration = calibration_scores(&model_prefix, "indel")?;
    let threshold =
        |name: &str| -> Option<f64> { scalar(parser, name).and_then(|value| value.parse().ok()) };
    let snp_threshold = threshold("snp-calibration-sensitivity-threshold");
    let indel_threshold = threshold("indel-calibration-sensitivity-threshold");
    if snp_calibration.is_none()
        && scalar(parser, "snp-calibration-sensitivity-threshold").is_some()
    {
        return Err(bad_input(format!(
            "The snp-calibration-sensitivity-threshold argument was specified, but no SNP \
             calibration scores were provided in the model files with the prefix {model_prefix}."
        )));
    }
    if indel_calibration.is_none()
        && scalar(parser, "indel-calibration-sensitivity-threshold").is_some()
    {
        return Err(bad_input(format!(
            "The indel-calibration-sensitivity-threshold argument was specified, but no INDEL \
             calibration scores were provided in the model files with the prefix {model_prefix}."
        )));
    }
    let scores_path = format!("{prefix}.scores.hdf5");
    validate_output_files(&[&scores_path])?;

    // The first pass. The annotations file is written before anything scores it.
    let extracted = first()?;
    let labels = extracted.labels.clone();
    let any_extracted = !extracted.is_empty();
    if any_extracted {
        write_file(annotations_path, &extracted.into_hdf5(names))?;
    }

    // `readAnnotationsAndWriteScoresToHDF5`, from the file the pass just wrote.
    let tmp_dir = java_tmp_dir(parser);
    let python = (backend == "PYTHON_SCRIPT")
        .then(|| (script.as_deref().unwrap_or_default(), tmp_dir.as_str()));
    let mut scores = Vec::new();
    let mut is_snp = Vec::new();
    if any_extracted {
        let names = read_annotation_names(annotations_path)?;
        let rows = read_annotation_rows(annotations_path)?;
        let snp = read_label(annotations_path, extract::SNP_LABEL)?;
        let mut all = vec![f64::NAN; rows.len()];
        if wants(extract::VariantType::Snp) {
            score_variant_type(&model_prefix, "snp", &names, &rows, &snp, &mut all, python)?;
        }
        if wants(extract::VariantType::Indel) {
            let indel: Vec<bool> = snp.iter().map(|snp| !*snp).collect();
            score_variant_type(
                &model_prefix,
                "indel",
                &names,
                &rows,
                &indel,
                &mut all,
                python,
            )?;
        }
        let mut file = Hdf5File::new();
        file.double_array("/data/scores", &all);
        write_file(&scores_path, &file.to_bytes())?;
        scores = all;
        is_snp = snp;
    }
    let distribution = |calibration: &Option<Vec<f64>>| -> Result<_, Thrown> {
        match calibration {
            Some(values) if values.is_empty() => Err(port_limit("An empty calibration set")),
            Some(values) => Ok(Some(EmpiricalDistribution::load(values))),
            None => Ok(None),
        }
    };
    let snp_converter = distribution(&snp_calibration)?;
    let indel_converter = distribution(&indel_calibration)?;
    let double_format = argument(parser, "double-format").unwrap_or_default();

    second(
        header,
        Rescorer {
            start,
            keys: &keys,
            double_format: &double_format,
            scores: &scores,
            is_snp: &is_snp,
            labels: &labels,
            next: 0,
            snp: (&snp_converter, snp_threshold),
            indel: (&indel_converter, indel_threshold),
        },
    )?;
    Ok(None)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A directory that a run beside this one is using, whose process id is the same in its own
    /// container, is left to it.
    #[test]
    fn a_script_directory_takes_no_name_in_use() {
        let id = std::process::id();
        let tmp = std::env::temp_dir().join(format!("gatk-script-directories-{id}"));
        let _ = std::fs::remove_dir_all(&tmp);
        for n in 0..64 {
            std::fs::create_dir_all(tmp.join(format!("x.{id}.{n}/used"))).expect("a directory");
        }
        let made = ScriptDirectory::under(&tmp.display().to_string(), "x.").expect("a directory");
        assert_eq!(std::fs::read_dir(&made.0).expect("it is there").count(), 0);
        drop(made);
        assert_eq!(std::fs::read_dir(&tmp).expect("it is there").count(), 64);
        std::fs::remove_dir_all(&tmp).expect("it is there");
    }
}
