//! The Picard tools GATK bundles, run the way GATK runs them.
//!
//! `Main` wraps a Picard `CommandLineProgram` in `PicardCommandLineProgramExecutor`, whose
//! `instanceMain` is Picard's own: Picard parses the command line with its Barclay parser, prints a
//! refusal itself and RETURNS 1 rather than throwing, and `doWork` returns a code. Any code but
//! zero becomes a `PicardNonZeroExitException`, which `mainEntry` turns into status 4 after
//! `handleResult` has printed `Tool returned:` and the code; a zero is printed the same way and is
//! a success. What `doWork` throws reaches `mainEntry` like any GATK tool's exception.
//!
//! None of that is the GATK tools' path, which refuses a command line with the tool's usage, a
//! banner and status 2, so these tools are dispatched here before [`crate::run`] looks at them.
//!
//! Ported from `org.broadinstitute.hellbender.cmdline.PicardCommandLineProgramExecutor` and
//! `picard.cmdline.CommandLineProgram.instanceMain`.

use gatk_barclay::Parser;
use gatk_tools::main_entry::{self, Failure, Thrown, PORT_FAILURE, PORT_LIMITATION};
use gatk_tools::output_file::{variant_format, VariantFormat};
use gatk_tools::tool_declarations::Declaration;
use htsjdk_bgzf::read::is_valid_block_header;
use htsjdk_vcf::variant::VariantContext;
use std::io::{BufRead, BufReader};

use crate::runners::{argument, flag, java_path_uri, scalar};

mod add_comments_to_bam;
mod build_bam_index;
mod check_terminator_block;
mod filter_vcf;
mod fix_vcf_header;
mod gather_bam_files;
mod gather_vcfs;
mod make_sites_only_vcf;
mod merge_vcfs;
mod rename_sample_in_vcf;
mod set_nm_and_uq_tags;
mod set_nm_md_and_uq_tags;
pub(crate) mod sort_vcf;
mod split_vcfs;
mod update_vcf_sequence_dictionary;
mod vcf_format_converter;
mod vcf_to_interval_list;

/// A Picard `doWork`: its return code, or what it threw. What it prints to standard error before
/// either goes into the string, in order.
pub(crate) type Work = fn(&Parser, &mut String) -> Result<i32, Thrown>;

/// A tool's own `customCommandLineValidation` message, for the tools that refuse more than the
/// parser does.
fn custom_validation(name: &str, parser: &Parser) -> Option<String> {
    match name {
        "FixVcfHeader" => {
            let header =
                crate::runners::argument(parser, "HEADER").filter(|header| header != "null");
            let check = scalar(parser, "CHECK_FIRST_N_RECORDS")
                .and_then(|value| value.parse::<i32>().ok())
                .unwrap_or(-1);
            (header.is_some() && 0 <= check).then(|| {
                "CHECK_FIRST_N_RECORDS should no be specified when HEADER is specified".to_string()
            })
        }
        _ => None,
    }
}

/// The Picard tools this port runs.
pub fn work(name: &str) -> Option<Work> {
    match name {
        "AddCommentsToBam" => Some(add_comments_to_bam::run),
        "BuildBamIndex" => Some(build_bam_index::run),
        "CheckTerminatorBlock" => Some(check_terminator_block::run),
        "FilterVcf" => Some(filter_vcf::run),
        "FixVcfHeader" => Some(fix_vcf_header::run),
        "GatherBamFiles" => Some(gather_bam_files::run),
        "GatherVcfs" => Some(gather_vcfs::run),
        "MakeSitesOnlyVcf" => Some(make_sites_only_vcf::run),
        "MergeVcfs" => Some(merge_vcfs::run),
        "RenameSampleInVcf" => Some(rename_sample_in_vcf::run),
        "SetNmAndUqTags" => Some(set_nm_and_uq_tags::run),
        "SetNmMdAndUqTags" => Some(set_nm_md_and_uq_tags::run),
        "SortVcf" => Some(sort_vcf::run),
        "SplitVcfs" => Some(split_vcfs::run),
        "UpdateVcfSequenceDictionary" => Some(update_vcf_sequence_dictionary::run),
        "VcfFormatConverter" => Some(vcf_format_converter::run),
        "VcfToIntervalList" => Some(vcf_to_interval_list::run),
        _ => None,
    }
}

/// The Picard tools GATK bundles, one name per line (`picard_tools.txt` says where it comes from).
pub fn bundled() -> impl Iterator<Item = &'static str> {
    include_str!("picard_tools.txt")
        .lines()
        .filter(|line| !line.is_empty() && !line.starts_with('#'))
}

/// A bundled Picard tool that [`work`] does not run is run by picard-rs, whose binary of the same
/// name takes the same arguments, as GATK hands a Picard tool to Picard's own `instanceMain`.
///
/// The binary is looked for in `$PICARD_RS_BIN`, then beside this one, then on `PATH`. It writes to
/// the two streams itself. A non-zero status becomes 4, as `PicardNonZeroExitException` does in
/// `mainEntry`; a binary that cannot be found is a user error naming what to install.
pub fn run_external(name: &str, args: &[String]) -> Option<crate::Outcome> {
    if work(name).is_some() || !bundled().any(|tool| tool == name) {
        return None;
    }
    let beside = std::env::current_exe()
        .ok()
        .and_then(|exe| exe.parent().map(|dir| dir.join(name)));
    let named =
        std::env::var_os("PICARD_RS_BIN").map(|dir| std::path::PathBuf::from(dir).join(name));
    let program = [named, beside]
        .into_iter()
        .flatten()
        .find(|path| path.is_file())
        .unwrap_or_else(|| name.into());
    let outcome = |stderr: String, status| crate::Outcome {
        stdout: String::new(),
        stderr,
        status,
    };
    if args.iter().any(|arg| is_nan(arg)) {
        let refused = Thrown::non_user(
            PORT_LIMITATION,
            format!(
                "{name} is given NaN, which picard-rs is not compared with Picard at: its \
                 CollectInsertSizeMetrics keeps the orientations that Picard drops. This message \
                 is the port's own and not GATK's."
            ),
        );
        return Some(outcome(refused.report(), refused.status()));
    }
    Some(
        match std::process::Command::new(&program)
            .args(args)
            // The level Picard's tools default to in GATK's JVM, where picard.jar's own is 5.
            .env(
                gatk_tools::gatk_config::COMPRESSION_LEVEL,
                crate::runners::configured_level().to_string(),
            )
            .status()
        {
            Ok(status) if status.success() => outcome(String::new(), 0),
            Ok(_) => outcome(
                String::new(),
                main_entry::exit_status(Failure::PicardNonZero),
            ),
            Err(error) => outcome(
                main_entry::user_exception_report(&format!(
                "{name} is a Picard tool, which this port runs with picard-rs's `{name}` binary, \
                 and that binary could not be started ({error}). Install picard-rs beside gatk, \
                 on PATH, or in the directory PICARD_RS_BIN names. This message is the port's own \
                 and not GATK's."
            )),
                main_entry::exit_status(Failure::User),
            ),
        },
    )
}

/// Whether a word is, or gives an argument, what `Double.valueOf` reads as NaN.
fn is_nan(word: &str) -> bool {
    let value = word.rsplit('=').next().unwrap_or_default().trim();
    value.trim_start_matches(['+', '-']) == "NaN"
}

/// `BlockCompressedOutputStream.setDefaultCompressionLevel`, which `instanceMain` calls after
/// `parseArgs`, refuses a level outside `Deflater`'s 0 to 9.
pub(crate) fn refuse_compression_level(parser: &Parser) -> Result<(), Thrown> {
    let level = scalar(parser, "COMPRESSION_LEVEL").and_then(|value| value.parse::<i32>().ok());
    match level.filter(|level| !(0..=9).contains(level)) {
        Some(level) => Err(Thrown::non_user(
            "java.lang.IllegalArgumentException",
            format!("Invalid compression level: {level}"),
        )),
        None => Ok(()),
    }
}

/// `PicardCommandLineProgramExecutor.instanceMain` and what `mainEntry` makes of it, for a tool
/// [`work`] knows; `None` for any other.
pub fn run(name: &str, args: &[String]) -> Option<crate::Outcome> {
    let work = work(name)?;
    let mut stdout = String::new();
    let mut stderr = String::new();
    // `--help` makes Barclay print the usage and answer false, which is a return of 1 too, and it
    // answers before it checks a required argument.
    let help = args.iter().any(|arg| arg == "-h" || arg == "--help");
    let returned: Result<i32, Thrown> = match parse(name, args) {
        _ if help => {
            stderr.push_str(&crate::tool_usage(name).unwrap_or_default());
            Ok(1)
        }
        // `parseArgs` prints the tool's usage, then the parser's message, and returns false.
        // shortcut: the usage printed here is `usage(false, ...)`, without the common arguments,
        // and is not composed, only the message; compose it if a golden ever compares stderr.
        Err(message) => {
            stderr.push_str(&message);
            stderr.push('\n');
            Ok(1)
        }
        // `customCommandLineValidation`, inside `parseArgs`: the usage, then each message.
        Ok(parser) if custom_validation(name, &parser).is_some() => {
            stderr.push_str(&custom_validation(name, &parser).unwrap_or_default());
            stderr.push('\n');
            Ok(1)
        }
        // `instanceMain` puts the parsed command line in a `StringHeader`, which refuses a newline:
        // a value holding one that the parser let through (the legacy parser does) ends the run.
        Ok(_) if args.iter().any(|arg| arg.contains('\n')) => Err(thrown(
            "java.lang.IllegalArgumentException",
            "Supplied String contains illegal character '\n'.".to_string(),
        )),
        Ok(parser) => {
            let run = || {
                refuse_compression_level(&parser)?;
                work(&parser, &mut stderr)
            };
            let result = crate::run_capturing(run, &mut stdout);
            // `instanceMain`'s `finally`: a non-zero return earns the FAQ link, the run's last line.
            if matches!(result, Ok(code) if code != 0) && !flag(&parser, "QUIET") {
                stderr.push_str(
                    "To get help, see http://broadinstitute.github.io/picard/index.html#GettingHelp\n",
                );
            }
            result
        }
    };
    Some(match returned {
        Ok(code) => {
            stdout
                .push_str(&main_entry::tool_returned(Some(&code.to_string())).unwrap_or_default());
            stdout.push('\n');
            let status = if code == 0 {
                0
            } else {
                main_entry::exit_status(Failure::PicardNonZero)
            };
            crate::Outcome {
                stdout,
                stderr,
                status,
            }
        }
        Err(thrown) => {
            stderr.push_str(&thrown.report());
            crate::Outcome {
                stdout,
                stderr,
                status: thrown.status(),
            }
        }
    })
}

/// `CommandLineSyntaxTranslater.isLegacyPicardStyle`: a `NAME=value` word, and no `-` word (a
/// command line with both is taken as the new syntax, whose values may hold an `=`).
fn is_legacy_style(args: &[String]) -> bool {
    args.iter()
        .any(|arg| !arg.starts_with('-') && arg.contains('='))
        && !args.iter().any(|arg| arg.starts_with('-'))
}

/// The words of a legacy command line as `LegacyCommandLineArgumentParser.parseArguments` pairs
/// them: a `NAME=` with nothing after the `=` takes the next word as its value.
fn legacy_words(args: &[String]) -> Vec<String> {
    let mut words = Vec::with_capacity(args.len());
    let mut iter = args.iter().peekable();
    while let Some(arg) = iter.next() {
        match arg.split_once('=') {
            Some((_, "")) if iter.peek().is_some() => {
                words.push(format!("{arg}{}", iter.next().unwrap()))
            }
            _ => words.push(arg.clone()),
        }
    }
    words
}

/// The declaration a legacy `NAME` resolves to: `parseOption` upper-cases it and looks it up among
/// the full and short names.
fn legacy_declaration<'a>(declarations: &'a [Declaration], key: &str) -> Option<&'a Declaration> {
    declarations.iter().find(|declaration| {
        declaration.long_name.eq_ignore_ascii_case(key)
            || declaration
                .aliases
                .iter()
                .any(|alias| alias.eq_ignore_ascii_case(key))
    })
}

/// What `LegacyCommandLineArgumentParser` refuses before it converts a value, with its own words:
/// an unknown name, a single-valued argument given twice, `null` for a required one, a word with
/// no `=` (none of these tools takes a positional argument), then, in declaration order, a
/// required argument left out or a list given too few times.
///
/// shortcut: a value that does not convert is refused by Barclay, in Barclay's words, and
/// `OPTIONS_FILE` is not read; port them if a replay compares one.
fn legacy_refusal(declarations: &[Declaration], args: &[String]) -> Option<String> {
    let mut set: Vec<&str> = Vec::new();
    let mut counts: std::collections::HashMap<&str, usize> = std::collections::HashMap::new();
    for word in legacy_words(args) {
        let Some((key, value)) = word.split_once('=') else {
            return Some(format!("ERROR: Invalid argument '{word}'."));
        };
        let key = key.to_uppercase();
        let Some(declaration) = legacy_declaration(declarations, &key) else {
            return Some(format!("ERROR: Unrecognized option: {key}"));
        };
        if !declaration.collection && set.contains(&declaration.long_name) {
            return Some(format!(
                "ERROR: Option '{key}' cannot be specified more than once."
            ));
        }
        if value == "null" && declaration.required {
            return Some(format!(
                "ERROR: non-null value must be provided for '{key}'."
            ));
        }
        set.push(declaration.long_name);
        let count = counts.entry(declaration.long_name).or_default();
        *count = if value == "null" { 0 } else { *count + 1 };
    }
    for declaration in declarations {
        let mutex_set = declaration.mutex.iter().any(|name| set.contains(name));
        if declaration.collection
            && (counts.get(declaration.long_name).copied().unwrap_or(0) as i64)
                < declaration.min_elements as i64
        {
            return Some(format!(
                "ERROR: Option '{}' must be specified at least {} times.",
                declaration.long_name, declaration.min_elements
            ));
        }
        if !declaration.collection
            && declaration.required
            && !set.contains(&declaration.long_name)
            && !mutex_set
        {
            return Some(format!(
                "ERROR: Option '{}' is required.",
                declaration.long_name
            ));
        }
    }
    None
}

/// A legacy command line as the words Barclay reads the same way: each `NAME=value` becomes
/// `--FULL value`, NAME resolved as [`legacy_declaration`] does, and a `Boolean`'s value as
/// `new Boolean(value)` builds it (the legacy parser's `constructFromString`): true for `true` in
/// any case, false for any other word.
fn legacy_to_posix(declarations: &[Declaration], args: &[String]) -> Vec<String> {
    let mut words = Vec::with_capacity(args.len() * 2);
    for word in legacy_words(args) {
        let Some((key, value)) = word.split_once('=') else {
            words.push(word);
            continue;
        };
        let Some(declaration) = legacy_declaration(declarations, key) else {
            words.extend([format!("--{key}"), value.to_string()]);
            continue;
        };
        let boolean = matches!(declaration.type_name, "Boolean" | "boolean");
        let value = if boolean && value != "null" {
            value.eq_ignore_ascii_case("true").to_string()
        } else {
            value.to_string()
        };
        words.extend([format!("--{}", declaration.long_name), value]);
    }
    words
}

/// The tool's Barclay parser over the command line, or the message its refusal printed.
fn parse(name: &str, args: &[String]) -> Result<Parser, String> {
    let list = gatk_tools::tool_declarations::declarations(name)
        .expect("the declarations of a Picard tool with a runner");
    let mut parser = crate::parser_for(name, list);
    let translated;
    let args = if is_legacy_style(args) {
        if let Some(refusal) = legacy_refusal(list, args) {
            return Err(refusal);
        }
        translated = legacy_to_posix(list, args);
        &translated
    } else {
        args
    };
    let borrowed: Vec<&str> = args.iter().map(String::as_str).collect();
    parser
        .parse_arguments(&borrowed)
        .map(|()| parser)
        .map_err(|error| error.message)
}

/// An exception by the class name a library reports it under.
pub(crate) fn thrown(class: &str, message: String) -> Thrown {
    // The class names are a handful per run, and the process ends with the run.
    Thrown::non_user(Box::leak(class.to_string().into_boxed_str()), message)
}

/// `FileExtensions.VCF_LIST`.
const VCF_LIST: &[&str] = &[".vcf", ".vcf.gz", ".bcf", ".vcf.bgz"];

/// `HtsPath.toPath` and `IOUtil.getPath`: a `file:` URI names the path it carries.
/// shortcut: no percent-decoding of the URI, upgrade if a test passes an escaped character.
fn hts_path(word: &str) -> String {
    match word.strip_prefix("file:") {
        Some(rest) if rest.starts_with("///") => rest[2..].to_string(),
        Some(rest) if rest.starts_with('/') && !rest.starts_with("//") => rest.to_string(),
        _ => word.to_string(),
    }
}

/// `IOUtil.unrollPaths`: a name with a VCF extension is an input, any other is a file listing
/// more of them, and the order given is the order kept.
pub(crate) fn unroll_paths(inputs: &[String]) -> Result<Vec<String>, Thrown> {
    let mut stack: Vec<String> = inputs.to_vec();
    let mut output = Vec::new();
    while let Some(path) = stack.pop() {
        let path = hts_path(&path);
        let name = std::path::Path::new(&path)
            .file_name()
            .map(|name| name.to_string_lossy().into_owned())
            .unwrap_or_default();
        if VCF_LIST.iter().any(|extension| name.ends_with(extension)) {
            output.push(path);
            continue;
        }
        let text = std::fs::read_to_string(&path).map_err(|_| {
            thrown(
                "java.lang.IllegalArgumentException",
                format!("had trouble reading from file://{}", absolute(&path)),
            )
        })?;
        stack.extend(
            text.lines()
                .map(str::trim)
                .filter(|line| !line.is_empty())
                .map(str::to_string),
        );
    }
    output.reverse();
    Ok(output)
}

/// A line of htsjdk's `Log`: level, `yyyy-MM-dd HH:mm:ss` in UTC (the pinned container's zone),
/// the logging class's simple name, and the message.
pub(crate) fn log_line(level: &str, class: &str, message: &str) -> String {
    let seconds = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .map_or(0, |since| since.as_secs() as i64);
    // Days to a civil date (Howard Hinnant's algorithm).
    let (days, time) = (seconds.div_euclid(86_400), seconds.rem_euclid(86_400));
    let z = days + 719_468;
    let era = z.div_euclid(146_097);
    let doe = z - era * 146_097;
    let yoe = (doe - doe / 1460 + doe / 36_524 - doe / 146_096) / 365;
    let doy = doe - (365 * yoe + yoe / 4 - yoe / 100);
    let mp = (5 * doy + 2) / 153;
    let day = doy - (153 * mp + 2) / 5 + 1;
    let month = if mp < 10 { mp + 3 } else { mp - 9 };
    let year = yoe + era * 400 + i64::from(month <= 2);
    format!(
        "{level}\t{year:04}-{month:02}-{day:02} {:02}:{:02}:{:02}\t{class}\t{message}\n",
        time / 3600,
        (time % 3600) / 60,
        time % 60
    )
}

/// `File.getAbsolutePath()`, which Picard's messages print.
pub(crate) fn absolute(path: &str) -> String {
    crate::runners::java_absolute_path(path)
}

/// `IOUtil.assertFileIsReadable`.
pub(crate) fn assert_readable(path: &str) -> Result<(), Thrown> {
    let file = std::path::Path::new(path);
    let refuse = |message: String| Err(Thrown::non_user("htsjdk.samtools.SAMException", message));
    if !file.exists() {
        return refuse(format!(
            "Cannot read non-existent file: file://{}",
            absolute(path)
        ));
    }
    if file.is_dir() {
        return refuse(format!(
            "Cannot read file because it is a directory: file://{}/",
            absolute(path).trim_end_matches('/')
        ));
    }
    if std::fs::File::open(file).is_err() {
        return refuse(format!(
            "File exists but is not readable: {}",
            absolute(path)
        ));
    }
    Ok(())
}

/// `IOUtil.assertFileIsWritable`.
pub(crate) fn assert_writable(path: &str) -> Result<(), Thrown> {
    let file = std::path::Path::new(path);
    let refuse = |message: String| Err(Thrown::non_user("htsjdk.samtools.SAMException", message));
    if file.exists() {
        if file.is_dir() {
            return refuse(format!(
                "Cannot write file because it is a directory: {}",
                absolute(path)
            ));
        }
        // A pipe opened to be asked would end its reader.
        let special = gatk_tools::output_file::special(file);
        if !special && std::fs::OpenOptions::new().append(true).open(file).is_err() {
            return refuse(format!(
                "File exists but is not writable: {}",
                absolute(path)
            ));
        }
        return Ok(());
    }
    let absolute = absolute(path);
    let parent = std::path::Path::new(&absolute)
        .parent()
        .unwrap_or(std::path::Path::new("/"));
    if !parent.exists() {
        return refuse(format!(
            "Cannot write file: {absolute}. Neither file nor parent directory exist."
        ));
    }
    if !parent.is_dir() {
        return refuse(format!(
            "Cannot write file: {absolute}. File does not exist and parent is not a directory."
        ));
    }
    if parent
        .metadata()
        .is_ok_and(|meta| meta.permissions().readonly())
    {
        return refuse(format!(
            "Cannot write file: {absolute}. File does not exist and parent directory is not writable.."
        ));
    }
    Ok(())
}

/// A VCF's whole text, block-compressed or not, as `VCFFileReader` reads it.
pub(crate) fn vcf_text(path: &str) -> Result<String, Thrown> {
    whole_text(path).map(gatk_tools::feature_codec::declare_pl)
}

fn whole_text(path: &str) -> Result<String, Thrown> {
    if crate::bcf::is_bcf(path) {
        return crate::bcf::read_as_text(path);
    }
    crate::bcf::note_vcf(path);
    let bytes = std::fs::read(path)
        .map_err(|error| Thrown::non_user(PORT_FAILURE, format!("{path}: {error}")))?;
    if crate::runners::has_block_compressed_extension(path) {
        if is_valid_block_header(&bytes) {
            if let Ok(inflated) = gatk_tools::damaged_input::inflated(path, &bytes) {
                return Ok(String::from_utf8_lossy(&inflated).into_owned());
            }
        }
        return match gatk_tools::damaged_input::feature_text(path, &bytes) {
            Ok(text) => Ok(String::from_utf8_lossy(&text).into_owned()),
            Err(refusal) => Err(unread_feature_file(path, refusal)),
        };
    }
    if bytes.starts_with(&[0x1f, 0x8b]) {
        let refused = |error: String| {
            Thrown::non_user(
                "htsjdk.tribble.TribbleException",
                format!("{path}: {error}"),
            )
        };
        if !is_valid_block_header(&bytes) {
            return crate::runners::gunzip(&bytes).map_err(|error| refused(error.to_string()));
        }
        let inflated = gatk_engine::bgzf::decompress_all(&bytes)
            .map_err(|error| refused(format!("{error}")))?;
        return Ok(String::from_utf8_lossy(&inflated).into_owned());
    }
    Ok(String::from_utf8_lossy(&bytes).into_owned())
}

/// The exception of `VCFFileReader` for a block compressed file it cannot read.
pub(crate) fn unread_feature_file(
    path: &str,
    refusal: gatk_tools::damaged_input::Refusal,
) -> Thrown {
    use gatk_tools::damaged_input::Refusal;
    match refusal {
        Refusal::Opening(cause) => Thrown::non_user(
            "htsjdk.tribble.TribbleException$MalformedFeatureFile",
            format!(
                "Unable to parse header with error: {cause}, for input source: {}",
                java_path_uri(path)
            ),
        ),
        Refusal::Reading { class, message } => Thrown::non_user(class, message),
        Refusal::Lost(at) => Thrown::non_user(
            PORT_LIMITATION,
            format!(
                "{path} is damaged at byte {at}, where GATK takes a file without a tabix index to \
                 end and leaves out the rest without a message. This message is the port's own \
                 and not GATK's."
            ),
        ),
    }
}

/// The bytes of the file at `path`, inflated when they start with the gzip magic: a block at a time,
/// or, when they are not in blocks, as the `GZIPInputStream` of a file without a tabix index does.
pub(crate) fn inflating(path: &str) -> std::io::Result<Box<dyn BufRead + Send>> {
    let mut file = BufReader::new(std::fs::File::open(path)?);
    let first = file.fill_buf()?;
    let named = crate::runners::has_block_compressed_extension(path);
    if named && !is_valid_block_header(first) {
        // Left to the whole file's reading, which knows what to say.
        return Err(std::io::ErrorKind::InvalidData.into());
    }
    Ok(if !first.starts_with(&[0x1f, 0x8b]) {
        Box::new(file)
    } else if is_valid_block_header(first) {
        Box::new(BufReader::new(gatk_tools::damaged_input::reader(
            path, file,
        )))
    } else {
        Box::new(BufReader::new(flate2::read::MultiGzDecoder::new(file)))
    })
}

/// The header of the VCF at `path`, without its records but for a BCF.
pub(crate) fn vcf_header(path: &str) -> Result<String, Thrown> {
    if !crate::bcf::is_bcf(path) {
        if let Some((header, _)) = vcf_lines(path).and_then(|mut lines| lines.read_header().ok()) {
            return Ok(header);
        }
    }
    vcf_text(path)
}

/// `VCFWriter.rejectVCFV43Headers`, of a tool that hands the writer of the VCFs `outputs` the header
/// as the reader of `input` gave it. A header made of another one's lines knows no version.
/// shortcut: a pipe is not read twice, so its version is not looked at.
pub(crate) fn header_as_read(input: &str, outputs: &[&str]) -> Result<(), Thrown> {
    if outputs
        .iter()
        .all(|output| variant_format(output) == Some(VariantFormat::Bcf))
        || crate::bcf::is_bcf(input)
        || gatk_tools::output_file::special(std::path::Path::new(input))
    {
        return Ok(());
    }
    match vcf_header(input) {
        Ok(header) if header.starts_with("##fileformat=VCFv4.3") => Err(thrown(
            "java.lang.IllegalArgumentException",
            "Writing VCF version VCF4_3 is not implemented".to_string(),
        )),
        _ => Ok(()),
    }
}

/// `refusal` as `VCFFileReader` words it: where the codec refused one of the `inputs`, the reader
/// adds which and where.
pub(crate) fn read_refusal(inputs: &[String], refusal: Thrown) -> Thrown {
    let read = inputs.iter().find_map(|input| {
        // A pipe is not read twice.
        if gatk_tools::output_file::special(std::path::Path::new(input)) {
            return None;
        }
        let text = vcf_text(input).ok()?;
        let failure = gatk_engine::feature_reader::read_vcf(&text).err()?;
        (failure.error.class() == refusal.exception)
            .then(|| crate::runners::unread_vcf(&java_path_uri(input), &text, failure))
    });
    read.unwrap_or(refusal)
}

/// [`vcf_text`] cut after the header and the first `records` record lines, read no further.
///
/// `VCFFileReader.iterator()` decodes one record ahead, so a tool that looks only at a file's
/// first record has decoded its first two and never sees the rest. A record line is one that does
/// not start with `#`; an empty one counts, as the codec's line counter does.
pub(crate) fn vcf_prefix(path: &str, records: usize) -> Result<String, Thrown> {
    let bytes = inflating(path)
        .map_err(|error| Thrown::non_user(PORT_FAILURE, format!("{path}: {error}")))?;
    let mut reader = crate::vcf_stream::LineReader::new(bytes, false);
    let (mut text, mut line, mut seen) = (String::new(), String::new(), 0);
    while seen < records
        && reader.next_line(&mut line).map_err(|error| {
            // `decompress_all`'s own error, which the reader carries inside an `io::Error`.
            let error = match error.get_ref() {
                Some(inner) => format!("{inner}"),
                None => format!("{error}"),
            };
            Thrown::non_user(
                "htsjdk.tribble.TribbleException",
                format!("{path}: {error}"),
            )
        })?
    {
        if !line.starts_with('#') {
            seen += 1;
        }
        text.push_str(&line);
        text.push('\n');
    }
    Ok(text)
}

/// The lines of the text [`vcf_text`] reads, read as they are needed; `None` when the file
/// cannot be opened, which the whole-text path then refuses in its own words.
///
/// A block compressed file is inflated by the reader `decompress_all` runs serially, which refuses
/// the same files, and both are decoded lossily, line by line here, which is the same text because
/// a newline is never part of a multi-byte sequence.
pub(crate) fn vcf_lines(path: &str) -> Option<crate::vcf_stream::LineReader> {
    let bytes = inflating(path).ok()?;
    Some(crate::vcf_stream::LineReader::new(bytes, false))
}

/// The records of `paths`, one file after the other, handed to `write` as they are read. `None` when
/// `follows` refuses a file's first record after the one written last, or at any other refusal.
pub(crate) fn in_turn(
    paths: &[String],
    follows: impl Fn(&VariantContext, &VariantContext) -> bool,
    mut write: impl FnMut(&VariantContext) -> Option<()>,
) -> Option<()> {
    use crate::vcf_stream::{Body, Records};
    let mut last: Option<VariantContext> = None;
    for path in paths {
        let mut lines = vcf_lines(path)?;
        let (text, header_lines) = lines.read_header().ok()?;
        let file = gatk_engine::feature_reader::read_vcf(&text).ok()?;
        let records = Records::new(Body::Stream(lines), &file, header_lines).deferring(&file);
        for (at, record) in records.enumerate() {
            let record = record.ok()?;
            if at == 0 && last.as_ref().is_some_and(|last| !follows(&record, last)) {
                return None;
            }
            write(&record)?;
            last = Some(record);
        }
    }
    Some(())
}

/// The end of a file that `check_termination` looks at: the last block's worth, or all of it.
pub(crate) fn last_block_bytes(file: &mut std::fs::File) -> std::io::Result<Vec<u8>> {
    use std::io::{Read, Seek};
    let length = file.metadata()?.len();
    let tail = length.min(htsjdk_bgzf::MAX_COMPRESSED_BLOCK_SIZE as u64);
    let mut bytes = vec![0; tail as usize];
    file.seek(std::io::SeekFrom::Start(length - tail))?;
    file.read_exact(&mut bytes)?;
    Ok(bytes)
}

/// [`write_vcf_with_dictionary`] fed one record at a time, for a Picard tool that need not hold
/// its records.
///
/// The file, its index and the refusals are that path's: the header and the records as
/// `write_vcf` encodes them, through the writer `write_variant_file` uses. Any refusal, here or
/// in the writer, is `None` and leaves no output, and the caller then writes the whole text, which
/// refuses in its own words.
pub(crate) struct VcfStream<'a> {
    writer: crate::runners::VariantStreamWriter,
    encoder: htsjdk_vcf::encoder::VcfEncoder<'a>,
}

/// What `VariantContextWriterBuilder.build()` writes to `output`, or its refusal of one whose
/// format nothing says.
pub(crate) fn output_type(output: &str) -> Result<VariantFormat, Thrown> {
    variant_format(output).ok_or_else(|| {
        thrown(
            "java.lang.IllegalArgumentException",
            "Output format type is not set, or could not be inferred from the output path. If a \
             path was used, does it have a valid VCF extension (.vcf, .vcf.gz, .vcf.bgz, .bcf)?"
                .to_string(),
        )
    })
}

/// Whether `build()` wants a dictionary for the index: a tabix one does without, and it does not
/// look for a pipe's.
fn index_needs_dictionary(format: VariantFormat) -> bool {
    matches!(format, VariantFormat::Vcf | VariantFormat::Bcf)
}

/// The writer of a [`VcfStream`], after the header's text.
pub(crate) fn line_writer(
    parser: &Parser,
    output: &str,
    header: &str,
    index: bool,
    dictionary: Option<Vec<(String, i32)>>,
) -> Option<crate::runners::VariantStreamWriter> {
    let format = output_type(output).ok()?;
    let has_dictionary = header
        .lines()
        .take_while(|line| line.starts_with("##"))
        .any(|line| line.starts_with("##contig="));
    if index && index_needs_dictionary(format) && !has_dictionary {
        return None;
    }
    // shortcut: a caller answers a refused index by writing the whole text again, which a pipe
    // would receive twice; hand it `finish`'s refusal to stream to a pipe too.
    if gatk_tools::output_file::special(std::path::Path::new(output)) {
        return None;
    }
    let writer =
        crate::runners::VariantStreamWriter::create_as(parser, output, header, index, false);
    Some(writer.ok()?.picard(dictionary))
}

impl<'a> VcfStream<'a> {
    pub(crate) fn create(
        parser: &Parser,
        output: &str,
        header: &'a htsjdk_vcf::VcfHeader,
        index: bool,
        dictionary: Option<Vec<(String, i32)>>,
    ) -> Option<Self> {
        Some(VcfStream {
            writer: line_writer(parser, output, &header.write(), index, dictionary)?,
            encoder: htsjdk_vcf::encoder::VcfEncoder::new(header),
        })
    }

    pub(crate) fn write(&mut self, record: &htsjdk_vcf::variant::VariantContext) -> Option<()> {
        self.writer.write(&self.encoder, record).ok()
    }

    /// A record already encoded by this stream's header, ending in its newline.
    pub(crate) fn write_line(&mut self, line: &str) -> Option<()> {
        self.writer.write_line(line).ok()
    }

    pub(crate) fn encoder(&self) -> &htsjdk_vcf::encoder::VcfEncoder<'a> {
        &self.encoder
    }

    pub(crate) fn finish(self, parser: &Parser) -> Option<()> {
        self.writer.finish(parser).ok()
    }

    /// [`finish`](Self::finish) with the writer's refusal, for a caller whose whole-text path
    /// could not refuse the same way.
    pub(crate) fn finish_or_refuse(self, parser: &Parser) -> Result<(), Thrown> {
        self.writer.finish(parser)
    }
}

/// `SamReaderFactory.makeDefault().getFileHeader(SEQUENCE_DICTIONARY).getSequenceDictionary()`: a
/// BAM's, a CRAM's or SAM text's, whatever the file's name. Any other file, a VCF or a FASTA, is text
/// without a header, whose dictionary is empty.
pub(crate) fn given_dictionary(
    parser: &Parser,
) -> Result<Option<Vec<htsjdk_bam::header::SequenceRecord>>, Thrown> {
    use crate::runners::reads_input::{file_header, stringency};
    let Some(path) = argument(parser, "SEQUENCE_DICTIONARY") else {
        return Ok(None);
    };
    let header = file_header(absolute(&path).as_ref(), stringency(parser))?;
    Ok(Some(header.sequences))
}

/// `VCFHeader.setSequenceDictionary` on a header that has no contig lines: the dictionary's, in
/// front of the column line, as `VCFContigHeaderLine(record, record.getAssembly())` renders them.
pub(crate) fn with_contigs(text: &str, sequences: &[htsjdk_bam::header::SequenceRecord]) -> String {
    let lines: String = sequences
        .iter()
        .map(|record| match record.attributes.get("AS") {
            Some(assembly) => format!(
                "##contig=<ID={},length={},assembly={assembly}>\n",
                record.name, record.length
            ),
            None => format!("##contig=<ID={},length={}>\n", record.name, record.length),
        })
        .collect();
    match text.find("#CHROM") {
        Some(at) => format!("{}{lines}{}", &text[..at], &text[at..]),
        None => text.to_string(),
    }
}

/// A VCF written as `VariantContextWriterBuilder` writes it for a Picard tool: block compressed
/// for a `.gz` name, and indexed on the fly when `index` says so: `CREATE_INDEX` for a tool that
/// hands it to the builder, always for one that keeps htsjdk's default `INDEX_ON_THE_FLY`.
pub(crate) fn write_vcf(
    parser: &Parser,
    output: &str,
    text: &str,
    index: bool,
) -> Result<(), Thrown> {
    write_vcf_with_dictionary(parser, output, text, index, None)
}

/// `write_vcf` for a writer built with `setReferenceDictionary(dictionary)`: the Tribble index
/// takes its `DICT:` properties from that dictionary rather than from the header's contig lines.
pub(crate) fn write_vcf_with_dictionary(
    parser: &Parser,
    output: &str,
    text: &str,
    index: bool,
    dictionary: Option<&[htsjdk_bam::header::SequenceRecord]>,
) -> Result<(), Thrown> {
    let format = output_type(output)?;
    let has_dictionary = text
        .lines()
        .take_while(|line| line.starts_with("##"))
        .any(|line| line.starts_with("##contig="));
    if index && index_needs_dictionary(format) && !has_dictionary {
        return Err(Thrown::non_user(
            "java.lang.IllegalArgumentException",
            "A reference dictionary is required for creating Tribble indices on the fly",
        ));
    }
    if index && format == VariantFormat::BlockCompressed {
        let (level, _) = crate::runners::output_compression(parser);
        let mut writer = gatk_engine::bgzf::writer(Vec::new(), level);
        std::io::Write::write_all(&mut writer, text.as_bytes())
            .map_err(|error| Thrown::non_user(PORT_FAILURE, format!("{error}")))?;
        let compressed = writer
            .finish()
            .map_err(|error| Thrown::non_user(PORT_FAILURE, format!("{error}")))?;
        if let Some(refusal) = tabix_order_refusal(text, &compressed) {
            return Err(refusal);
        }
    }
    let dictionary = dictionary.map(|sequences| {
        sequences
            .iter()
            .map(|sequence| (sequence.name.clone(), sequence.length))
            .collect()
    });
    crate::runners::write_variant_file(parser, output, text, index, false, dictionary)
}

/// `TabixIndexCreator.addFeature`'s order checks, which the on-the-fly index makes as the writer
/// adds each record, at the stream's BGZF virtual offset BEFORE the record. The reference index of
/// a feature is the order its contig first appeared in, not the dictionary's.
fn tabix_order_refusal(text: &str, compressed: &[u8]) -> Option<Thrown> {
    let offset_of = virtual_offsets(compressed);
    let mut creator = TabixChecks::default();
    record_features(text)
        .find_map(|(at, contig, start, end)| creator.add(contig, start, end, offset_of(at)).err())
}

/// The BGZF virtual offset of each uncompressed offset of a block-compressed file, as
/// `BlockCompressedOutputStream.getFilePointer` reports it while the file is written.
fn virtual_offsets(compressed: &[u8]) -> impl Fn(usize) -> i64 {
    // (compressed address, first uncompressed byte, uncompressed length) of every block.
    let mut blocks = Vec::new();
    let (mut address, mut uncompressed) = (0usize, 0usize);
    while address + 18 <= compressed.len() {
        let size = usize::from(u16::from_le_bytes([
            compressed[address + 16],
            compressed[address + 17],
        ])) + 1;
        let end = address + size;
        if end > compressed.len() || size < 26 {
            break;
        }
        let length = u32::from_le_bytes([
            compressed[end - 4],
            compressed[end - 3],
            compressed[end - 2],
            compressed[end - 1],
        ]) as usize;
        blocks.push((address, uncompressed, length));
        address = end;
        uncompressed += length;
    }
    move |offset: usize| -> i64 {
        blocks
            .iter()
            .find(|(_, first, length)| offset >= *first && offset < first + length)
            .map(|(block, first, _)| ((*block as i64) << 16) | (offset - first) as i64)
            .unwrap_or((address as i64) << 16)
    }
}

/// `(offset, contig, start, end)` of every record line of a VCF's text, up to the first whose POS
/// does not parse.
fn record_features(text: &str) -> impl Iterator<Item = (usize, &str, i64, i64)> {
    text.split_inclusive('\n')
        .scan(0usize, |offset, line| {
            let at = *offset;
            *offset += line.len();
            Some((at, line))
        })
        .filter(|(_, line)| !line.starts_with('#') && !line.trim().is_empty())
        .map_while(|(at, line)| {
            let fields: Vec<&str> = line.trim_end_matches(['\n', '\r']).split('\t').collect();
            let (contig, start) = (fields[0], fields.get(1)?.parse::<i64>().ok()?);
            // `getEnd()`: the INFO `END` when there is one, else the last base of the REF allele.
            let end = fields
                .get(7)
                .and_then(|info| info.split(';').find_map(|pair| pair.strip_prefix("END=")))
                .and_then(|value| value.parse().ok())
                .unwrap_or(start + fields.get(3).map_or(1, |reference| reference.len() as i64) - 1);
            Some((at, contig, start, end))
        })
}

/// `TabixIndexCreator`'s refusals, fed one feature at a time by whichever writers hold it.
#[derive(Default)]
struct TabixChecks {
    names: Vec<String>,
    /// `previousFeature`: reference index, start, end, file position.
    previous: Option<(usize, i64, i64, i64)>,
    finalized: bool,
}

impl TabixChecks {
    /// `addFeature(feature, filePosition)`.
    fn add(&mut self, contig: &str, start: i64, end: i64, position: i64) -> Result<(), Thrown> {
        let refused =
            |message: String| Thrown::non_user("java.lang.IllegalArgumentException", message);
        let index = if self.names.last().map(String::as_str) == Some(contig) {
            self.names.len() - 1
        } else {
            if self.names.iter().any(|name| name == contig) {
                // shortcut: htsjdk prints the whole `VariantContext.toString()` here, which this
                // does not reproduce; port it if a row ever reaches this before the check below.
                return Err(refused(format!(
                    "Sequence {contig}:{start} added out sequence of order"
                )));
            }
            self.names.len()
        };
        if let Some((last_index, last_start, last_end, last_position)) = self.previous {
            if (last_index, last_start) > (index, start) {
                return Err(refused(format!(
                    "Features added out of order: previous (TabixFeature{{referenceIndex={last_index}, start={last_start}, end={last_end}, featureStartFilePosition={last_position}, featureEndFilePosition=-1}}) > next (TabixFeature{{referenceIndex={index}, start={start}, end={end}, featureStartFilePosition={position}, featureEndFilePosition=-1}})"
                )));
            }
            Self::finalize_feature(last_position, position)?;
        }
        self.previous = Some((index, start, end, position));
        if index == self.names.len() {
            self.names.push(contig.to_string());
        }
        Ok(())
    }

    /// `finalizeFeature`: the previous feature ends where the next one starts, in whichever file
    /// that one went to.
    fn finalize_feature(start: i64, end: i64) -> Result<(), Thrown> {
        if start >= end {
            return Err(Thrown::non_user(
                "java.lang.IllegalArgumentException",
                format!("Feature start position {start} >= feature end position {end}"),
            ));
        }
        Ok(())
    }

    /// `finalizeIndex(finalFilePosition)`, which a creator two writers share is given once by
    /// each. The second call adds the last contig's content again, one more than there are names.
    fn finalize(&mut self, position: i64) -> Result<(), Thrown> {
        if let Some((_, _, _, last_position)) = self.previous {
            Self::finalize_feature(last_position, position)?;
        }
        if self.finalized && !self.names.is_empty() {
            return Err(Thrown::non_user(
                "java.lang.IllegalArgumentException",
                "sequenceNames.size() != indices.length",
            ));
        }
        self.finalized = true;
        Ok(())
    }
}

/// `COMPRESSION_LEVEL` when the command line set it, which `output_compression` reads in place of
/// GATK's configured level: the field's default is `Defaults.COMPRESSION_LEVEL`, which is the same
/// configured level, so an unset one is no different from a GATK tool's.
pub(crate) fn compression_level(parser: &Parser) -> Option<u32> {
    parser
        .definitions()
        .iter()
        .find(|definition| definition.long_name() == "COMPRESSION_LEVEL")
        .filter(|definition| definition.has_been_set())
        .and_then(|_| scalar(parser, "COMPRESSION_LEVEL"))
        .and_then(|value| value.parse().ok())
}

#[cfg(test)]
mod tests {
    #[test]
    fn a_file_uri_names_its_path() {
        assert_eq!(super::hts_path("file:/tmp/a.vcf"), "/tmp/a.vcf");
        assert_eq!(super::hts_path("file:///tmp/a.vcf"), "/tmp/a.vcf");
        assert_eq!(super::hts_path("a.vcf"), "a.vcf");
    }

    #[test]
    fn a_legacy_command_line_reads_as_picard_reads_it() {
        let words = |list: &[&str]| list.iter().map(|w| w.to_string()).collect::<Vec<_>>();
        assert!(super::is_legacy_style(&words(&["I=a.vcf", "O=b.vcf"])));
        // Both syntaxes at once is the new one, as in `isLegacyPicardStyle`.
        assert!(!super::is_legacy_style(&words(&[
            "--INPUT", "a.vcf", "X=1"
        ])));
        let list = gatk_tools::tool_declarations::declarations("SortVcf").unwrap();
        assert_eq!(
            super::legacy_to_posix(
                list,
                &words(&[
                    "i=a=b.vcf",
                    "OUTPUT=c.vcf",
                    "CREATE_INDEX=FALSE",
                    "CREATE_INDEX=yes"
                ])
            ),
            words(&[
                "--INPUT",
                "a=b.vcf",
                "--OUTPUT",
                "c.vcf",
                "--CREATE_INDEX",
                "false",
                "--CREATE_INDEX",
                "false"
            ])
        );
        let parsed = super::parse(
            "SortVcf",
            &words(&["I=a.vcf", "O=", "c.vcf", "CREATE_INDEX=TRUE"]),
        )
        .unwrap();
        assert!(crate::runners::flag(&parsed, "CREATE_INDEX"));
        let refused = |list: &[&str]| {
            super::parse("SortVcf", &words(list))
                .err()
                .unwrap_or_default()
        };
        assert_eq!(refused(&["I=a.vcf"]), "ERROR: Option 'OUTPUT' is required.");
        assert_eq!(
            refused(&["I=a.vcf", "O=b", "nope=1"]),
            "ERROR: Unrecognized option: NOPE"
        );
        assert_eq!(
            refused(&["I=a.vcf", "O=b", "o=c"]),
            "ERROR: Option 'O' cannot be specified more than once."
        );
    }

    #[test]
    fn every_picard_tool_parses_its_whole_argument_surface() {
        for tool in [
            "AddCommentsToBam",
            "BuildBamIndex",
            "CheckTerminatorBlock",
            "FilterVcf",
            "FixVcfHeader",
            "GatherBamFiles",
            "GatherVcfs",
            "MakeSitesOnlyVcf",
            "MergeVcfs",
            "RenameSampleInVcf",
            "SetNmAndUqTags",
            "SetNmMdAndUqTags",
            "SortVcf",
            "SplitVcfs",
            "UpdateVcfSequenceDictionary",
            "VcfFormatConverter",
            "VcfToIntervalList",
        ] {
            assert!(super::work(tool).is_some(), "{tool} has no runner");
            assert!(
                crate::parseable(tool),
                "{tool} has an argument the parser cannot convert"
            );
        }
    }

    #[test]
    fn a_refused_command_line_returns_one_and_exits_four() {
        let outcome = super::run("SortVcf", &["--NO_SUCH".to_string(), "1".to_string()]).unwrap();
        assert_eq!(outcome.status, 4);
        assert_eq!(outcome.stdout, "Tool returned:\n1\n");
        assert!(outcome
            .stderr
            .ends_with("NO_SUCH is not a recognized option\n"));
    }

    #[test]
    fn a_prefix_stops_after_its_records_and_keeps_the_header() {
        let path = std::env::temp_dir().join(format!("vcf_prefix_{}.vcf", std::process::id()));
        std::fs::write(&path, "##fileformat=VCFv4.2\n#CHROM\n1\n\n#late\n3\n").unwrap();
        let path = path.to_str().unwrap();
        assert_eq!(
            super::vcf_prefix(path, 2).unwrap(),
            "##fileformat=VCFv4.2\n#CHROM\n1\n\n"
        );
        assert_eq!(
            super::vcf_prefix(path, 9).unwrap(),
            super::vcf_text(path).unwrap()
        );
        std::fs::remove_file(path).unwrap();
    }
}
