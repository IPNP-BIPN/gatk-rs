//! The three Funcotator tools that take a folder of data sources: `FuncotatorDataSourceDownloader`,
//! which fetches one, and `FuncotateSegments` and `Funcotator`, which annotate from one.
//!
//! A module of its own under the runners, because the three share the folder's plumbing and none
//! of it is anybody else's. It reaches the runners' private helpers (the walker startup, the VCF
//! writer's arguments) through `super`.

use super::*;

use gatk_engine::contig_spans::ContigSpans;
use gatk_engine::interval::SimpleInterval;
pub(super) use gatk_tools::gatk_path::file_uri as java_file_uri;

/// `FuncotatorDataSourceDownloader`: a data source archive copied, checked and unpacked.
///
/// The statics are [`gatk_tools::funcotator_data_source_downloader`]; this is `onStartup` and
/// `doWork` in their order:
///
/// * **the three startup refusals**, data source kind first, reference second, the testing pair
///   third;
/// * **the checksum is read before the copy** when `--validate-integrity` is set, so a missing or
///   empty checksum file refuses with nothing written;
/// * **the copier refuses an existing destination before it opens the source**, unless
///   `--overwrite-output-file`, which is the one refusal a bucket path reaches without the network;
/// * **a checksum mismatch leaves the copy on disk**, because validation follows the copy;
/// * **`--extract-after-download` unpacks into the destination's PARENT**, refusing any entry whose
///   path exists unless overwriting.
///
/// The bucket (gs://) is read through htsjdk-nio, as GATK reads it through NIO.
pub fn funcotator_data_source_downloader(parser: &Parser) -> Outcome {
    use gatk_tools::funcotator_data_source_downloader as dl;

    let arguments = dl::Arguments {
        somatic: flag(parser, "somatic"),
        germline: flag(parser, "germline"),
        hg38: flag(parser, "hg38"),
        hg19: flag(parser, "hg19"),
        testing_data_sources_path: argument(parser, "testing-override-path-for-datasources"),
        testing_sha256_path: argument(parser, "testing-override-path-for-datasources-sha256"),
    };
    dl::startup(&arguments).map_err(|error| Thrown::user(error.message()))?;
    let validate = flag(parser, "validate-integrity");
    let overwrite = flag(parser, "overwrite-output-file");
    let extract = flag(parser, "extract-after-download");

    // `doWork`: somatic before germline, and within each HG38 before HG19; the testing override is
    // the fallthrough.
    let bucket = |kind: dl::DataSourceKind| {
        let reference = if arguments.hg38 { 38 } else { 19 };
        (
            dl::data_sources_path(kind, reference),
            dl::checksum_path(kind, reference),
        )
    };
    let (source, checksum_source) = if arguments.somatic {
        bucket(dl::DataSourceKind::Somatic)
    } else if arguments.germline {
        bucket(dl::DataSourceKind::Germline)
    } else {
        (
            arguments
                .testing_data_sources_path
                .clone()
                .expect("startup checked the testing path"),
            arguments
                .testing_sha256_path
                .clone()
                .expect("startup checked the testing checksum"),
        )
    };
    let in_bucket = |path: &str| path.starts_with("gs://");

    // `getOutputLocation`: the given file, or the source's own file name in the working directory.
    let output = argument(parser, "output");
    let destination = dl::output_location(
        output.as_deref().map(std::path::Path::new),
        std::path::Path::new(&source),
    )
    .display()
    .to_string();
    let destination_uri = java_file_uri(&destination);
    let source_uri = if in_bucket(&source) {
        source.clone()
    } else {
        java_file_uri(&source)
    };

    // `readSha256SumFromPath`, before the copy.
    let expected = if validate {
        let checksum_uri = if in_bucket(&checksum_source) {
            checksum_source.clone()
        } else {
            java_file_uri(&checksum_source)
        };
        let contents = htsjdk_nio::read(&checksum_source).map_err(|_| {
            Thrown::user(format!(
                "Could not read in sha256sum from file: {checksum_uri}"
            ))
        })?;
        let text = String::from_utf8_lossy(&contents);
        Some(
            dl::expected_sha256(&java_first_line(&text), &checksum_uri)
                .map_err(|error| Thrown::user(error.message()))?,
        )
    } else {
        None
    };

    // `initiateCopy`: the existing destination first, then the copy.
    if std::path::Path::new(&destination).exists() && !overwrite {
        return Err(Thrown {
            failure: Failure::User,
            exception:
                "org.broadinstitute.hellbender.exceptions.UserException$CouldNotCreateOutputFile",
            message: Some(format!(
                "Couldn't write file {destination_uri} because Download aborted!  Output data sources file already exists!"
            )),
        });
    }
    let copy_refusal = || {
        Thrown::user(format!(
            "Could not copy file: {source_uri} -> {destination_uri}"
        ))
    };
    // The source is opened before the destination, so a missing source leaves nothing behind, and a
    // destination that cannot be written refuses before the archive (16 GB) is fetched.
    let checksum = copy_hashed(&source, &destination).map_err(|_| copy_refusal())?;

    if let Some(expected) = expected {
        dl::validate_integrity(&checksum, &expected)
            .map_err(|error| Thrown::user(error.message()))?;
    }

    if extract {
        let parent = std::path::Path::new(&destination)
            .parent()
            .map(|parent| parent.to_path_buf())
            .unwrap_or_default();
        extract_tar_gz(&destination, &parent, overwrite)?;
    }
    Ok(Some("true".to_string()))
}

/// `source` copied to `destination` a buffer at a time, and its SHA-256 in upper-case hexadecimal.
fn copy_hashed(source: &str, destination: &str) -> std::io::Result<String> {
    use sha2::Digest;
    use std::io::{Read, Write};

    let mut input = htsjdk_nio::open(source)?;
    let mut output = std::fs::File::create(destination)?;
    let mut hash = sha2::Sha256::new();
    let mut buffer = vec![0u8; 1 << 20];
    loop {
        let read = input.read(&mut buffer)?;
        if read == 0 {
            break;
        }
        hash.update(&buffer[..read]);
        output.write_all(&buffer[..read])?;
    }
    Ok(gatk_tools::funcotator_data_source_downloader::print_hex_binary(&hash.finalize()))
}

/// `Files.lines(path).findFirst()`: the first line, which is ABSENT for an empty file and empty
/// for a file that starts with a line break.
fn java_first_line(text: &str) -> String {
    text.split(['\n', '\r'])
        .next()
        .unwrap_or_default()
        .to_string()
}

/// `IOUtils.extractTarGz(tarGz, destination, overwrite)`: every entry resolved against the
/// destination, an existing path refused unless overwriting, a directory, a link or a file created.
/// The archive is streamed (16 GB), as GATK streams it, so a refusal leaves the entries before it on
/// disk.
///
/// Two entries GATK gets wrong are not reproduced. One that leads out of the destination (`../x`, or
/// a link to it) is written there by GATK and refused here. A hard link names a member of the
/// archive; GATK looks for it in the working directory. A FIFO, which GATK makes, is refused too.
fn extract_tar_gz(
    archive: &str,
    destination: &std::path::Path,
    overwrite: bool,
) -> Result<(), Thrown> {
    use std::path::{Component, Path, PathBuf};

    let archive_uri = java_file_uri(archive);
    let refusal =
        |_: std::io::Error| Thrown::user(format!("Could not extract data from: {archive_uri}"));
    let refused = || refusal(std::io::ErrorKind::InvalidData.into());
    let stays_inside = |path: &Path| {
        path.components()
            .all(|part| matches!(part, Component::CurDir | Component::Normal(_)))
    };
    let file = std::fs::File::open(archive).map_err(refusal)?;
    let gunzipped = flate2::read::MultiGzDecoder::new(std::io::BufReader::new(file));
    for entry in tar::Archive::new(gunzipped).entries().map_err(refusal)? {
        let mut entry = entry.map_err(refusal)?;
        let kind = entry.header().entry_type();
        if kind.is_pax_global_extensions() {
            continue;
        }
        let name = String::from_utf8_lossy(&entry.path_bytes()).into_owned();
        if kind.is_fifo() || !stays_inside(Path::new(&name)) {
            return Err(refused());
        }
        // `resolve(name).normalize()`: the components without the `.`s.
        let path: PathBuf = destination.join(&name).components().collect();
        if path.exists() && !overwrite {
            return Err(Thrown::user(format!(
                "Output destination already exists: {}",
                java_file_uri(&path.display().to_string())
            )));
        }
        // A pre-POSIX archive marks a directory by its trailing slash alone.
        if kind.is_dir() || name.ends_with('/') {
            std::fs::create_dir_all(&path).map_err(refusal)?;
            continue;
        }
        let parent = path.parent().unwrap_or(destination);
        std::fs::create_dir_all(parent).map_err(refusal)?;
        if !kind.is_symlink() && !kind.is_hard_link() {
            let mut file = std::fs::File::create(&path).map_err(refusal)?;
            std::io::copy(&mut entry, &mut file).map_err(refusal)?;
            continue;
        }
        let link = entry.link_name().map_err(refusal)?.ok_or_else(refused)?;
        if path.symlink_metadata().is_ok() {
            std::fs::remove_file(&path).map_err(refusal)?;
        }
        if kind.is_hard_link() {
            if !stays_inside(&link) {
                return Err(refused());
            }
            std::fs::hard_link(destination.join(&link), &path).map_err(refusal)?;
            continue;
        }
        // Up only at the start, and from the link's real directory: no link made here leads out.
        let depth = |path: &Path| {
            path.join(".")
                .canonicalize()
                .map(|p| p.components().count())
        };
        let depth = depth(parent)
            .map_err(refusal)?
            .saturating_sub(depth(destination).map_err(refusal)?);
        let up = |part: &Component| *part == Component::ParentDir;
        let climb = link.components().take_while(up).count();
        if climb > depth || !stays_inside(&link.components().skip(climb).collect::<PathBuf>()) {
            return Err(refused());
        }
        std::os::unix::fs::symlink(&link, &path).map_err(refusal)?;
    }
    Ok(())
}

// ================================================================================================
// The data sources.
// ================================================================================================

use feature_queries::FeatureQueries;
use gatk_tools::funcotate_segments as fs;
use gatk_tools::funcotator_data_sources as ds;
use gatk_tools::funcotator_engine as fe;

/// `Properties.load(InputStream)`: Latin-1 lines of a key and a value parted by the first unescaped
/// `=`, `:` or blank, `#` and `!` comments, and a line ending in a lone backslash that the next one
/// goes on. `None` for a malformed `\u`, which it throws at.
fn java_properties(bytes: &[u8]) -> Option<std::collections::BTreeMap<String, String>> {
    const BLANK: [char; 3] = [' ', '\t', '\u{c}'];
    let unescaped = |text: &str| {
        let (mut out, mut rest) = (String::new(), text.chars());
        while let Some(c) = rest.next() {
            let escaped = if c == '\\' { rest.next() } else { None };
            out.push(match escaped {
                None => c,
                Some('t') => '\t',
                Some('n') => '\n',
                Some('r') => '\r',
                Some('f') => '\u{c}',
                Some('u') => {
                    let digits: String = rest.by_ref().take(4).collect();
                    let code = u32::from_str_radix(&digits, 16).ok();
                    code.filter(|_| digits.len() == 4)
                        .and_then(char::from_u32)?
                }
                Some(other) => other,
            });
        }
        Some(out)
    };
    let text: String = bytes.iter().map(|byte| *byte as char).collect();
    let text = text.replace("\r\n", "\n");
    let mut lines = text.split(['\n', '\r']);
    let mut out = std::collections::BTreeMap::new();
    while let Some(line) = lines.next() {
        let mut line = line.trim_start_matches(BLANK).to_string();
        if line.is_empty() || line.starts_with(['#', '!']) {
            continue;
        }
        while (line.len() - line.trim_end_matches('\\').len()) % 2 == 1 {
            line.pop();
            line.push_str(lines.next().unwrap_or_default().trim_start_matches(BLANK));
        }
        let mut escaped = false;
        let ends = |c: char| {
            let ends = !escaped && (c == '=' || c == ':' || BLANK.contains(&c));
            escaped = c == '\\' && !escaped;
            ends
        };
        let (key, value) = line.split_at(line.find(ends).unwrap_or(line.len()));
        let value = value.trim_start_matches(BLANK);
        let value = value.strip_prefix(['=', ':']).unwrap_or(value);
        let value = value.trim_start_matches(BLANK);
        out.insert(unescaped(key)?, unescaped(value)?);
    }
    Some(out)
}

/// A data source found under a folder: its config's path and properties, its type, and the file it
/// reads.
struct FoundSource {
    config_path: std::path::PathBuf,
    properties: std::collections::BTreeMap<String, String>,
    kind: fs::SourceType,
    file: std::path::PathBuf,
}

impl FoundSource {
    /// `getIsB37PropertyValue`.
    fn is_b37(&self) -> bool {
        (self.properties.get("isB37DataSource"))
            .is_some_and(|value| value.replace(' ', "").eq_ignore_ascii_case("true"))
    }

    /// How far ahead its features are read: `argument`, unless its config says.
    fn lookahead(&self, argument: i32) -> Result<i32, Thrown> {
        let Some(value) = self.properties.get("lookAheadCacheBp") else {
            return Ok(argument);
        };
        let value = value.replace(' ', "");
        match value.parse() {
            Ok(-1) => Ok(argument),
            Ok(bases) if bases >= 0 => Ok(bases),
            Ok(_) => Err(Thrown::non_user(
                "java.lang.IllegalArgumentException",
                "Query lookahead bases must be >= 0",
            )),
            Err(_) => Err(Thrown::non_user(
                "java.lang.NumberFormatException",
                format!("For input string: \"{value}\""),
            )),
        }
    }
}

/// `assertPathFilePropertiesField`: the file a config names, beside it unless the path is absolute.
fn named_file(
    config: &std::path::Path,
    properties: &std::collections::BTreeMap<String, String>,
    field: &str,
) -> Result<std::path::PathBuf, Thrown> {
    let directory = config.parent().expect("a config sits in a directory");
    let name = &properties[field];
    if name.contains("://") {
        return Err(Thrown::non_user(
            PORT_LIMITATION,
            format!(
                "The data source {} is remote ({name}), and this port reads local ones only. This message is the port's own and not GATK's.",
                properties["name"]
            ),
        ));
    }
    let path = directory.join(name);
    let problem = match std::fs::metadata(&path) {
        Err(_) => format!("{field} does not exist"),
        Ok(meta) if !meta.is_file() => format!(" {field} is not a regular file"),
        Ok(_) if std::fs::File::open(&path).is_err() => format!("{field} is not readable"),
        Ok(_) => return Ok(path),
    };
    Err(bad_input(format!(
        "ERROR in config file: {} - {problem}: {}",
        java_file_uri(&config.display().to_string()),
        java_absolute_path(&path.display().to_string())
    )))
}

/// `getAndValidateDataSourcesFromPaths`: the folders in natural order, each one's manifest
/// checked, then each source directory holding the reference version read for its config.
fn find_data_sources(
    directories: &[String],
    reference_version: &str,
    warnings: &mut Warnings,
) -> Result<Vec<FoundSource>, Thrown> {
    let mut sorted = directories.to_vec();
    sorted.sort();
    let mut found: Vec<FoundSource> = Vec::new();
    let mut names: Vec<String> = Vec::new();
    let mut has_gencode = false;
    for directory in &sorted {
        let path = std::path::Path::new(directory);
        if !path.is_dir() {
            return Err(Thrown::user(format!(
                "ERROR: Given data source path is not a valid directory: {}",
                java_file_uri(directory)
            )));
        }
        // `logDataSourcesInfo`: the version line, read with the new pattern only.
        let manifest = path.join("MANIFEST.txt");
        if let Ok(text) = std::fs::read_to_string(&manifest) {
            let version = text
                .lines()
                .filter(|line| line.starts_with("Version:"))
                .find_map(fs::parse_manifest_version);
            if let Some(version) = &version {
                match fs::validate_version(version) {
                    fs::VersionVerdict::Refused => {
                        return Err(Thrown::user(fs::version_refusal(Some(version))));
                    }
                    fs::VersionVerdict::DateUnrepresentable => {
                        // `LocalDate.of` threw inside the reader's catch-all, which logs the
                        // exception and keeps the folder.
                        if warnings.unseen() {
                            eprintln!(
                                "WARN  DataSourceUtils - Could not read MANIFEST.txt: unable to log data sources version information.\n{}",
                                local_date_exception(version.year, version.month, version.day)
                            );
                        }
                    }
                    fs::VersionVerdict::Acceptable => {}
                }
            }
        }
        let mut sources: Vec<std::path::PathBuf> = std::fs::read_dir(path)
            .map_err(|_| {
                Thrown::non_user(
                    "org.broadinstitute.hellbender.exceptions.GATKException",
                    format!("Unable to read contents of: {}", java_file_uri(directory)),
                )
            })?
            .filter_map(|entry| entry.ok().map(|entry| entry.path()))
            .filter(|p| p.is_dir())
            .collect();
        sources.sort();
        for source in sources {
            let under = source.join(reference_version);
            if !under.is_dir() {
                continue;
            }
            let under_text = under.display().to_string();
            let mut configs: Vec<std::path::PathBuf> = std::fs::read_dir(&under)
                .map_err(|_| {
                    Thrown::user(format!(
                        "Unable to read contents of: {}",
                        java_file_uri(&under_text)
                    ))
                })?
                .filter_map(|entry| entry.ok().map(|entry| entry.path()))
                .filter(|p| p.is_file() && p.extension().is_some_and(|e| e == "config"))
                .collect();
            configs.sort();
            if configs.len() > 1 {
                return Err(Thrown::user(format!(
                    "ERROR: Directory contains more than one config file: {}",
                    java_file_uri(&under_text)
                )));
            }
            let Some(config) = configs.pop() else {
                return Err(Thrown::user(format!(
                    "ERROR: Directory does not contain a config file: {}",
                    java_file_uri(&under_text)
                )));
            };
            let config_text = config.display().to_string();
            let config_uri = java_file_uri(&config_text);
            let properties = (std::fs::read(&config).ok())
                .and_then(|bytes| java_properties(&bytes))
                .ok_or_else(|| {
                    bad_input(format!(
                        "Unable to read from data source config file: {config_uri}"
                    ))
                })?;
            // The file is looked for once the keys every config has are there, before the type.
            if (fs::UNIVERSAL_KEYS.iter()).all(|key| properties.contains_key(*key)) {
                named_file(&config, &properties, "src_file")?;
            }
            let kind = fs::check_config(&config_uri, &properties).map_err(|error| Thrown {
                failure: Failure::User,
                exception: "org.broadinstitute.hellbender.exceptions.UserException$BadInput",
                message: Some(error.message()),
            })?;
            if kind == fs::SourceType::Gencode {
                named_file(&config, &properties, "gencode_fasta_path")?;
            }
            let name = properties["name"].clone();
            if names.contains(&name) {
                return Err(bad_input(format!(
                    "ERROR: contains more than one dataset of name: {name} - one is: {config_uri}"
                )));
            }
            names.push(name);
            has_gencode |= kind == fs::SourceType::Gencode;
            found.push(FoundSource {
                file: named_file(&config, &properties, "src_file")?,
                config_path: config,
                properties,
                kind,
            });
        }
    }
    if found.is_empty() {
        return Err(Thrown::user(format!(
            "ERROR: Could not find any data sources for given reference: {reference_version}"
        )));
    }
    if !has_gencode {
        return Err(Thrown::user("ERROR: a Gencode datasource is required!"));
    }
    Ok(found)
}

/// `LocalDate.of(year, month, day)`'s refusal, as log4j prints the exception's first line.
fn local_date_exception(year: i32, month: i32, day: i32) -> String {
    let _ = year;
    if !(1..=12).contains(&month) {
        return format!(
            "java.time.DateTimeException: Invalid value for MonthOfYear (valid values 1 - 12): {month}"
        );
    }
    if !(1..=31).contains(&day) {
        return format!(
            "java.time.DateTimeException: Invalid value for DayOfMonth (valid values 1 - 28/31): {day}"
        );
    }
    const MONTHS: [&str; 12] = [
        "JANUARY",
        "FEBRUARY",
        "MARCH",
        "APRIL",
        "MAY",
        "JUNE",
        "JULY",
        "AUGUST",
        "SEPTEMBER",
        "OCTOBER",
        "NOVEMBER",
        "DECEMBER",
    ];
    if day == 29 {
        format!("java.time.DateTimeException: Invalid date 'February 29' as '{year}' is not a leap year")
    } else {
        let name = MONTHS[(month - 1) as usize];
        let title = format!("{}{}", &name[..1], name[1..].to_lowercase());
        format!("java.time.DateTimeException: Invalid date '{title} {day}'")
    }
}

/// A data source's `DataSourceFuncotationFactory`: GENCODE's, or one of
/// [`gatk_tools::funcotator_data_sources`].
enum DataSource {
    Gencode(Box<GencodeSource>),
    Table(Box<TableSource>),
}

/// The GENCODE factory one source makes, with the genes its GTF holds.
struct GencodeSource {
    factory: fe::Factory,
    genes: ContigSpans<'static, fe::Gene>,
    /// `isB37DataSource`: its contigs carry B37's names.
    b37: bool,
    /// What its first query is refused with, when its GTF has no index.
    unindexed: Option<Thrown>,
}

/// Another one's, with what it reads.
struct TableSource {
    b37: bool,
    table: Table,
}

enum Table {
    Vcf(ds::VcfSource, Box<FeatureQueries>),
    Keyed(ds::KeyedTable),
    /// With what its first query is refused with, when it has no index.
    Located(ds::LocatedTable, Option<Thrown>),
    Cosmic(ds::Cosmic),
}

impl DataSource {
    fn table(b37: bool, table: Table) -> Self {
        DataSource::Table(Box::new(TableSource { b37, table }))
    }

    fn gencode(&self) -> Option<&GencodeSource> {
        match self {
            DataSource::Gencode(source) => Some(source),
            DataSource::Table(_) => None,
        }
    }

    /// `getSupportedFuncotationFields`.
    fn supported_fields(&self) -> Vec<String> {
        match self {
            DataSource::Gencode(source) => source.factory.supported_fields(),
            DataSource::Table(source) => {
                let fields = source.table.source().fields.iter();
                fields.map(|(field, _)| field.clone()).collect()
            }
        }
    }

    fn info_string(&self) -> String {
        match self {
            DataSource::Gencode(source) => source.factory.info_string(),
            DataSource::Table(source) => source.table.source().info_string(),
        }
    }
}

impl Table {
    fn source(&self) -> &ds::Source {
        match self {
            Table::Vcf(vcf, _) => &vcf.source,
            Table::Keyed(table) => &table.source,
            Table::Located(table, _) => &table.source,
            Table::Cosmic(cosmic) => &cosmic.source,
        }
    }
}

impl GencodeSource {
    /// `createFuncotations`: the genes the source has at the variant, then what they make of it.
    fn funcotations(
        &self,
        variant: &fe::Variant,
        query_contig: &str,
        reference: &ReferenceBases,
    ) -> Result<Vec<fe::Funcotation>, Thrown> {
        if let Some(unindexed) = &self.unindexed {
            return Err(unindexed.clone());
        }
        let span = (self.factory).query_span(fe::Span::new(variant.start, variant.end));
        let queried = SimpleInterval {
            contig: queried_contig(self.b37, query_contig),
            start: span.start,
            end: span.end,
        };
        let genes: Vec<&fe::Gene> = self.genes.overlapping(&queried).collect();
        let found = (self.factory).create_funcotations(variant, reference, &genes);
        reference.check()?;
        found.map_err(engine_thrown)
    }
}

impl TableSource {
    /// `createFuncotations`, for a `record` that `variant` is under the contig name the sources use,
    /// and for a transcript with these `funcotations`.
    fn funcotations(
        &mut self,
        record: &htsjdk_vcf::variant::VariantContext,
        variant: &fe::Variant,
        funcotations: &[fe::Funcotation],
    ) -> Result<Vec<fe::Funcotation>, Thrown> {
        let contig = queried_contig(self.b37, &variant.contig);
        let found = match &mut self.table {
            Table::Vcf(vcf, features) => {
                let records = features.records(&contig, variant.start, variant.end)?;
                vcf.funcotations(record, &records)
            }
            Table::Keyed(table) => table.funcotations(&variant.alternates, funcotations),
            Table::Located(_, Some(unindexed)) => return Err(unindexed.clone()),
            Table::Located(table, None) => {
                table.funcotations(&contig, variant.start, variant.end, &variant.alternates)
            }
            Table::Cosmic(cosmic) => cosmic.funcotations(variant, funcotations),
        };
        let found = found.map_err(engine_thrown)?;
        Ok(self.table.source().finish(found, &variant.alternates))
    }
}

/// `queryFeaturesFromFeatureContext`'s contig: a B37 data source is asked for B37's name.
fn queried_contig(b37: bool, contig: &str) -> String {
    if b37 {
        fe::hg19_to_b37_contig(contig)
    } else {
        contig.to_string()
    }
}

/// The settings every factory shares, from the command line.
struct FactorySettings {
    mode: fe::TranscriptSelectionMode,
    user_transcripts: Vec<String>,
    five_prime_flank: i32,
    three_prime_flank: i32,
    splice_site_window: i32,
    prefer_mane: bool,
    segment_funcotation: bool,
    min_bases_for_segment: i32,
    overrides: Vec<(String, String)>,
    severities: fe::Severities,
    lookahead: i32,
}

/// `createDataSourceFuncotationFactoriesForDataSources`.
fn create_factories(
    found: &[FoundSource],
    settings: &FactorySettings,
) -> Result<Vec<DataSource>, Thrown> {
    let mut out = Vec::new();
    for source in found {
        let table = match source.kind {
            fs::SourceType::Gencode => None,
            fs::SourceType::Vcf => Some(vcf_source(source, settings)?),
            fs::SourceType::SimpleXsv => Some(keyed_table(source, settings)?),
            fs::SourceType::LocatableXsv => Some(located_table(source, settings)?),
            fs::SourceType::Cosmic => Some(Table::Cosmic(ds::Cosmic::new(
                &source.properties["version"],
                &source.file,
                &settings.overrides,
            ))),
        };
        if let Some(table) = table {
            out.push(DataSource::table(source.is_b37(), table));
            continue;
        }
        source.lookahead(settings.lookahead)?;
        let gtf_path = &source.file;
        let fasta_path = named_file(
            &source.config_path,
            &source.properties,
            "gencode_fasta_path",
        )?;
        let file_name = gtf_path.file_name().unwrap_or_default().to_string_lossy();
        let gtf_uri = java_file_uri(&gtf_path.display().to_string());
        // Both GTF codecs look at the name first, so a compressed file has none.
        if !file_name.to_lowercase().ends_with(".gtf") {
            return Err(Thrown::user(format!(
                "Cannot read {gtf_uri} because no suitable codecs found"
            )));
        }
        let gencode = over_lines(gtf_path, |lines| fe::gencode_version(&file_name, lines))?;
        // `GENCODE_GTF_MIN_VERSION_NUM_INCLUSIVE`: an older header stops the codec that took the file.
        if gencode.is_some_and(|version| version < 19) {
            return Err(uninitialized(&gtf_uri));
        }
        missing_companion_refusal(&fasta_path.display().to_string())?;
        let genes = over_lines(gtf_path, |lines| fe::parse_gtf(lines, gencode))?;
        let genes = genes.map_err(engine_thrown)?;
        let name = source.properties["name"].clone();
        let version = source.properties["version"].clone();
        let mut factory = fe::Factory {
            name,
            version,
            ncbi_build: source.properties["ncbi_build_version"].clone(),
            mode: settings.mode,
            user_transcripts: settings.user_transcripts.clone(),
            five_prime_flank: settings.five_prime_flank,
            three_prime_flank: settings.three_prime_flank,
            splice_site_window: settings.splice_site_window,
            prefer_mane: settings.prefer_mane,
            ensembl: gencode.is_none(),
            segment_funcotation: settings.segment_funcotation,
            min_bases_for_segment: settings.min_bases_for_segment,
            overrides: Vec::new(),
            severities: settings.severities.clone(),
            transcripts: over_lines(&fasta_path, |lines| fe::TranscriptFasta::parse(lines))?,
        };
        // `initializeAnnotationOverrides`: the overrides this source supports.
        let supported = factory.supported_fields();
        factory.overrides = settings
            .overrides
            .iter()
            .filter(|(key, _)| supported.contains(key))
            .cloned()
            .collect();
        out.push(DataSource::Gencode(Box::new(GencodeSource {
            factory,
            // Held to the end of the run, as the source is.
            genes: ContigSpans::new(genes.leak()),
            b37: source.is_b37(),
            unindexed: unindexed(source, &gtf_uri),
        })));
    }
    Ok(out)
}

/// What `parse` makes of a data source file's lines, which are read as it takes them.
fn over_lines<T>(
    path: &std::path::Path,
    parse: impl FnOnce(&mut dyn Iterator<Item = String>) -> T,
) -> Result<T, Thrown> {
    let refused = || Thrown::user(format!("Couldn't read file {}", path.display()));
    let file = std::fs::File::open(path).map_err(|_| refused())?;
    let mut complete = true;
    let mut lines = std::io::BufRead::lines(std::io::BufReader::new(file)).map_while(|line| {
        complete = line.is_ok();
        line.ok()
    });
    let parsed = parse(&mut lines);
    drop(lines);
    complete.then_some(parsed).ok_or_else(refused)
}

/// `createVcfDataSource`: the file opened for the queries, then again by a `VCFFileReader`, which
/// will not do without an index.
fn vcf_source(source: &FoundSource, settings: &FactorySettings) -> Result<Table, Thrown> {
    let lookahead = source.lookahead(settings.lookahead)?;
    let path = source.file.display().to_string();
    let mut features = FeatureQueries::open(&path)?;
    features.lookahead = lookahead;
    let uri = java_file_uri(&path);
    let Some(file) = features.vcf() else {
        return Err(Thrown {
            failure: Failure::User,
            exception: "org.broadinstitute.hellbender.exceptions.UserException$WrongFeatureType",
            message: Some(format!(
                "File {uri} is of the wrong type. It should contain Features of type VariantContext, but instead contains Features of a different type."
            )),
        });
    };
    let (name, version) = (&source.properties["name"], &source.properties["version"]);
    feature_index_refusal(&format!("{name}:{}", absolute_path(&path)), &path)?;
    if !has_feature_index(&path) {
        return Err(Thrown::non_user(
            "htsjdk.tribble.TribbleException",
            format!("An index is required, but none found., for input source: {uri}"),
        ));
    }
    let vcf = ds::VcfSource::new(name, version, &file.header.lines, &settings.overrides);
    Ok(Table::Vcf(vcf, Box::new(features)))
}

/// `createSimpleXsvDataSource`, whose file `PathLineIterator` reads: inflated when its name says it
/// is compressed.
fn keyed_table(source: &FoundSource, settings: &FactorySettings) -> Result<Table, Thrown> {
    let path = source.file.display().to_string();
    let uri = java_file_uri(&path);
    let refused = |_| Thrown::user(format!("Error reading {uri}"));
    let bytes = std::fs::read(&source.file).map_err(refused)?;
    let text = if gatk_tools::sv_feature_codecs::has_block_compressed_extension(&path) {
        gunzip(&bytes).map_err(refused)?
    } else {
        String::from_utf8_lossy(&bytes).into_owned()
    };
    if text.is_empty() {
        return Err(Thrown {
            failure: Failure::Other,
            exception: "java.util.NoSuchElementException",
            message: None,
        });
    }
    ds::KeyedTable::new(&source.properties, &uri, &text, &settings.overrides)
        .map(Table::Keyed)
        .map_err(engine_thrown)
}

/// What `FeatureDataSource` says of a file whose codec will not read its header.
fn uninitialized(uri: &str) -> Thrown {
    Thrown::non_user(
        "org.broadinstitute.hellbender.exceptions.GATKException",
        format!("Error initializing feature reader for path {uri}"),
    )
}

/// What it says of a query to a source without an index, under the name the source goes by.
fn unindexed(source: &FoundSource, uri: &str) -> Option<Thrown> {
    (!has_feature_index(&source.file.display().to_string())).then(|| {
        Thrown::user(format!(
            "Input {uri} must support random access to enable queries by interval. If it's a file, \
             please index it using the bundled tool IndexFeatureFile"
        ))
    })
}

/// `createLocatableXsvDataSource`: the table is a feature input under its config's name.
fn located_table(source: &FoundSource, settings: &FactorySettings) -> Result<Table, Thrown> {
    source.lookahead(settings.lookahead)?;
    let config = java_file_uri(&source.config_path.display().to_string());
    // `AsciiLineReader`: a character a byte.
    let text: Option<String> = (std::fs::read(&source.file).ok())
        .map(|bytes| bytes.iter().map(|byte| *byte as char).collect());
    let table = text
        .and_then(|text| ds::LocatedTable::new(&source.properties, &text, &settings.overrides))
        .ok_or_else(|| uninitialized(&config))?;
    Ok(Table::Located(table, unindexed(source, &config)))
}

/// `splitAnnotationArgsIntoMap`: `KEY:VALUE` pairs into a `LinkedHashMap`.
fn annotation_map(values: &[String]) -> Result<Vec<(String, String)>, Thrown> {
    let mut out: Vec<(String, String)> = Vec::new();
    for value in values {
        let parts: Vec<&str> = value.split(':').collect();
        if parts.len() != 2 {
            return Err(bad_input(format!(
                "Argument annotation incorrectly formatted: {value}"
            )));
        }
        fe::put(&mut out, parts[0], parts[1].to_string());
    }
    Ok(out)
}

/// `processTranscriptList`: one value is tried as a file of IDs first.
fn transcript_list(values: &[String]) -> Vec<String> {
    let mut unique: Vec<String> = Vec::new();
    for value in values {
        if !unique.contains(value) {
            unique.push(value.clone());
        }
    }
    if unique.len() == 1 {
        if let Ok(text) = std::fs::read_to_string(&unique[0]) {
            let mut out: Vec<String> = Vec::new();
            for line in text.lines() {
                if !out.contains(&line.to_string()) {
                    out.push(line.to_string());
                }
            }
            return out;
        }
    }
    unique
}

/// `setVariantClassificationCustomSeverity`.
fn custom_severities(path: &str) -> Result<fe::Severities, Thrown> {
    let bytes = std::fs::read(path).map_err(|_| Thrown {
        failure: Failure::User,
        exception: "org.broadinstitute.hellbender.exceptions.UserException$CouldNotReadInputFile",
        message: Some(format!(
            "Couldn't read file. Error was: Custom severity file does not exist: {path}"
        )),
    })?;
    let text = String::from_utf8_lossy(&bytes);
    let malformed = |message: String| Thrown {
        failure: Failure::User,
        exception: "org.broadinstitute.hellbender.exceptions.UserException$MalformedFile",
        message: Some(format!("Unknown file is malformed: {message}")),
    };
    let mut severities = fe::Severities::default();
    let mut line_number = 1;
    for line in text.split('\n') {
        let line = line.strip_suffix('\r').unwrap_or(line);
        if line.is_empty() {
            continue;
        }
        let fields: Vec<&str> = line.split('\t').collect();
        if fields.len() != 2 {
            return Err(malformed(format!(
                "{path}:{line_number} has {} fields!  Each TSV line must have 2 fields!",
                fields.len()
            )));
        }
        let Ok(severity) = fields[1].parse::<i32>() else {
            return Err(malformed(format!(
                "{path}:{line_number}: severity is not an integer  ({})!  Custom severities must be integer values!",
                fields[1]
            )));
        };
        let Some(vc) = fe::VariantClassification::from_name(fields[0]) else {
            return Err(malformed(format!(
                "{path}:{line_number}: invalid/unknown variant classification specified (possible typo): {}",
                fields[0]
            )));
        };
        severities.custom.insert(vc, severity);
        line_number += 1;
    }
    Ok(severities)
}

/// What the output renderers take from the data sources and the user's annotations.
struct Rendering {
    /// `getDataSourceInfoString`.
    info: String,
    /// The fields the sources support, in their order.
    fields: Vec<String>,
    /// `getUnaccountedForAnnotations`: the user's defaults and overrides that no source supports.
    defaults: AnnotationPairs,
    overrides: AnnotationPairs,
    /// The two together, which a VCF lists as annotations of their own.
    manual: AnnotationPairs,
    excluded: Vec<String>,
    /// The fields a VCF lists.
    included: Vec<String>,
}

impl Rendering {
    fn new(
        parser: &Parser,
        sources: &[DataSource],
        defaults: &AnnotationPairs,
        overrides: &AnnotationPairs,
    ) -> Self {
        let fields: Vec<String> = (sources.iter())
            .flat_map(DataSource::supported_fields)
            .collect();
        let unaccounted = |map: &AnnotationPairs| -> AnnotationPairs {
            let left = map.iter().filter(|(key, _)| !fields.contains(key));
            left.cloned().collect()
        };
        let (defaults, overrides) = (unaccounted(defaults), unaccounted(overrides));
        let mut manual = defaults.clone();
        for (key, value) in &overrides {
            fe::put(&mut manual, key, value.clone());
        }
        let excluded = arguments(parser, "exclude-field");
        let included = fields.iter().chain(manual.iter().map(|(key, _)| key));
        let info: Vec<String> = sources.iter().map(DataSource::info_string).collect();
        Rendering {
            info: info.join(" | "),
            included: (included.filter(|field| !excluded.contains(field)))
                .cloned()
                .collect(),
            fields,
            defaults,
            overrides,
            manual,
            excluded,
        }
    }

    /// The MAF renderer, headed by the input's header lines and the tool's own.
    fn maf(
        &self,
        parser: &Parser,
        tool: &str,
        input: Vec<htsjdk_vcf::header::HeaderLine>,
    ) -> MafOutput {
        let own = in_hash_set_order(default_tool_vcf_header_lines(parser, tool));
        let lines = input.into_iter().chain(own);
        MafOutput {
            renderer: fe::MafRenderer::new(
                &self.fields,
                &self.defaults,
                &self.overrides,
                &self.excluded,
                &scalar(parser, "ref-version").unwrap_or_default(),
            ),
            header_lines: lines.map(|line| line.render()).collect(),
            info: self.info.clone(),
            text: String::new(),
        }
    }
}

/// The tool's two header lines in the order of the `HashSet` a MAF takes them from. Their hash
/// codes follow from their texts, so the order changes with the date in one of them.
fn in_hash_set_order(
    lines: Vec<htsjdk_vcf::header::HeaderLine>,
) -> Vec<htsjdk_vcf::header::HeaderLine> {
    use gatk_engine::java_hash::{hash_map_order, string_hash_code as hash};
    use htsjdk_vcf::header::HeaderLine;
    let plus = |code: i32, more: i32| code.wrapping_mul(31).wrapping_add(more);
    let hashed: Vec<(HeaderLine, i32)> = lines
        .into_iter()
        .map(|line| {
            let code = match &line {
                HeaderLine::Unstructured { key, value } => plus(hash(key), hash(value)),
                // `VCFSimpleHeaderLine`: the key, an empty value, the ID and the map of the fields.
                HeaderLine::Structured { key, fields } => {
                    let map = fields
                        .iter()
                        .fold(0i32, |sum, (k, v)| sum.wrapping_add(hash(k) ^ hash(v)));
                    plus(plus(plus(hash(key), 0), hash(&fields[0].1)), map)
                }
                _ => unreachable!("the tool's own lines are `source` and `GATKCommandLine`"),
            };
            (line, code)
        })
        .collect();
    hash_map_order(&hashed).expect("two lines do not crowd a bucket")
}

/// The reference as the factories read it, a stretch at a time.
struct ReferenceBases {
    source: std::cell::RefCell<gatk_engine::reference::ReferenceFileSource>,
    /// The factories ask under HG19's contig names, and the reference carries B37's.
    b37: bool,
    /// What a read was refused with, since [`Self::check`].
    refused: std::cell::RefCell<Option<Thrown>>,
}

impl ReferenceBases {
    fn open(path: &str, b37: bool) -> Result<Self, Thrown> {
        let source = gatk_engine::reference::ReferenceFileSource::open(std::path::Path::new(path))
            .map_err(|error| Thrown::user(format!("{error:?}")))?;
        Ok(ReferenceBases {
            source: source.into(),
            b37,
            refused: None.into(),
        })
    }

    fn check(&self) -> Result<(), Thrown> {
        self.refused.take().map_or(Ok(()), Err)
    }
}

impl fe::Reference for ReferenceBases {
    fn bases(&self, contig: &str, start: i64, end: i64) -> Vec<u8> {
        let (start, end) = (start.max(1), end.min(self.length(contig)));
        if end < start {
            return Vec::new();
        }
        let contig = queried_contig(self.b37, contig);
        let read = (self.source.borrow_mut()).query_windowed(&contig, start as i32, end as i32);
        read.unwrap_or_else(|error| {
            (self.refused).replace(Some(Thrown::user(format!("{error:?}"))));
            Vec::new()
        })
    }
    fn length(&self, contig: &str) -> i64 {
        let contig = queried_contig(self.b37, contig);
        let length = self.source.borrow().sequence_length(&contig);
        if length.is_none() {
            // `ReferenceContext.trimToContigLength`.
            self.refused.replace(Some(Thrown::user(format!(
                "Given reference file does not have data at the requested contig({contig})!"
            ))));
        }
        length.unwrap_or_default() as i64
    }
}

fn engine_thrown(fe::EngineError { class, message }: fe::EngineError) -> Thrown {
    if class.starts_with("org.broadinstitute.hellbender.exceptions.UserException") {
        Thrown {
            failure: Failure::User,
            exception: class,
            message: Some(message),
        }
    } else {
        Thrown::non_user(class, message)
    }
}

/// The date `MafOutputRenderer.writeHeader` stamps: `yyyymmdd'T'hhmmss`, where `mm` is the MINUTE
/// and `hh` the twelve-hour clock, in UTC as the pinned container runs.
fn maf_date() -> String {
    let seconds = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .map(|since| since.as_secs() as i64)
        .unwrap_or(0);
    let days = seconds.div_euclid(86_400);
    let time = seconds.rem_euclid(86_400);
    let z = days + 719_468;
    let era = z.div_euclid(146_097);
    let doe = z - era * 146_097;
    let yoe = (doe - doe / 1460 + doe / 36_524 - doe / 146_096) / 365;
    let doy = doe - (365 * yoe + yoe / 4 - yoe / 100);
    let mp = (5 * doy + 2) / 153;
    let day = doy - (153 * mp + 2) / 5 + 1;
    let month = if mp < 10 { mp + 3 } else { mp - 9 };
    let year = yoe + era * 400 + if month <= 2 { 1 } else { 0 };
    let hour = match (time / 3600) % 12 {
        0 => 12,
        h => h,
    };
    let minute = (time % 3600) / 60;
    let second = time % 60;
    format!("{year:04}{minute:02}{day:02}T{hour:02}{minute:02}{second:02}")
}

/// The MAF file's text, rendered row by row and headed when the first row arrives.
struct MafOutput {
    renderer: fe::MafRenderer,
    header_lines: Vec<String>,
    info: String,
    text: String,
}

impl MafOutput {
    /// The header, its columns those of the first row.
    fn header(&mut self, alternate: &fe::Allele, funcotations: &[fe::Funcotation]) {
        let date = maf_date();
        let row = self.renderer.row(alternate, funcotations);
        let columns: Vec<String> = row.into_iter().map(|(name, _)| name.into()).collect();
        self.text.push_str(&self.renderer.header(
            &columns,
            &self.header_lines,
            &[],
            crate::TOOLKIT_VERSION,
            &date,
            &self.info,
        ));
        self.renderer.header_written = true;
    }

    /// `write`: the count fields and dbSNP's status added, then a row per alternate and transcript.
    fn write(
        &mut self,
        alternates: &[fe::Allele],
        counts: Vec<fe::Funcotation>,
        map: &mut fe::FuncotationMap,
    ) {
        for transcript in map.transcripts() {
            map.add(&transcript, &counts);
            let dbsnp = ds::dbsnp_validation(map.get(&transcript));
            map.add(&transcript, &dbsnp);
        }
        for alternate in alternates {
            if alternate.0 == "*" {
                continue;
            }
            for transcript in map.transcripts() {
                if !self.renderer.header_written {
                    self.header(alternate, map.get(&transcript));
                }
                for (_, value) in self.renderer.row(alternate, map.get(&transcript)) {
                    self.text.push_str(&value);
                    self.text.push('\t');
                }
                self.text.pop();
                self.text.push('\n');
            }
        }
    }

    fn close(&mut self) -> String {
        if !self.renderer.header_written {
            self.header(&fe::Allele("AT".to_string()), &[]);
        }
        std::mem::take(&mut self.text)
    }
}

/// `SamplePairExtractor`: the tumor and its normal as Mutect2's header lines name them, else the one
/// sample there is as a tumor with no normal, else each sample named as a tumor with each named as a
/// normal.
fn sample_pairs(header: &htsjdk_vcf::VcfHeader) -> Vec<(String, String)> {
    use htsjdk_vcf::header::HeaderLine;
    let line = |name: &str| {
        header.lines.iter().find_map(|line| match line {
            HeaderLine::Unstructured { key, value } if key == name => Some(value.clone()),
            _ => None,
        })
    };
    if let Some(tumor) = line("tumor_sample") {
        return vec![(tumor, line("normal_sample").unwrap_or_default())];
    }
    if let [sample] = &header.samples[..] {
        return vec![(sample.clone(), String::new())];
    }
    let mut samples = header.samples.clone();
    samples.sort_by(|a, b| gatk_engine::java_hash::compare_strings(a, b));
    let named = |names: &'static [&str]| samples.iter().filter(|s| names.contains(&s.as_str()));
    named(&["TUMOR", "CASE", "MET"])
        .flat_map(|tumor| named(&["NORMAL", "CONTROL"]).map(|n| (tumor.clone(), n.clone())))
        .collect()
}

/// A `Match_Norm_Seq_Allele` column. In a record that is an indel, a deletion's is `-`, and where
/// the normal carries the REFERENCE an insertion's is what the alternate inserts.
fn match_norm_allele(
    record: &htsjdk_vcf::variant::VariantContext,
    alternate: &fe::Allele,
    allele: &htsjdk_vcf::allele::Allele,
) -> String {
    let reference = record.reference().base_string();
    // `VariantContext.isIndel()`: every alternate is one.
    let indel = record
        .alternate_alleles()
        .iter()
        .all(|a| !a.is_symbolic() && a.base_string().len() != reference.len());
    if indel && alternate.len() < reference.len() {
        "-".to_string()
    } else if indel && alternate.len() > reference.len() && allele.base_string() == reference {
        let bases = alternate.bases();
        bases.strip_prefix(&reference).unwrap_or(bases).to_string()
    } else {
        allele.base_string()
    }
}

/// `values[index]`, with what Java throws past the end.
fn value_at<T: ToString>(values: &[T], index: usize) -> Result<String, Thrown> {
    values.get(index).map(T::to_string).ok_or_else(|| {
        Thrown::non_user(
            "java.lang.ArrayIndexOutOfBoundsException",
            format!("Index {index} out of bounds for length {}", values.len()),
        )
    })
}

/// `CustomMafFuncotationCreator.createCustomMafCountFields`: the count columns from the tumor's
/// and the normal's genotypes, or their empty defaults when there is no pair.
fn maf_count_fields(
    alternates: &[fe::Allele],
    record: Option<&htsjdk_vcf::variant::VariantContext>,
    pair: Option<(&str, &str)>,
) -> Result<Vec<fe::Funcotation>, Thrown> {
    const NAMES: [&str; 7] = [
        "Match_Norm_Seq_Allele1",
        "Match_Norm_Seq_Allele2",
        "t_alt_count",
        "t_ref_count",
        "n_alt_count",
        "n_ref_count",
        "tumor_f",
    ];
    let mut out = Vec::new();
    for (index, alternate) in alternates.iter().enumerate() {
        let values: Vec<String> = match (record, pair) {
            (Some(record), Some((tumor, normal))) => {
                let tumor_g = record.genotypes.iter().find(|g| g.sample_name == tumor);
                let tumor_ad = tumor_g.and_then(|g| g.ad.clone());
                if let Some(ad) = &tumor_ad {
                    if ad.len() < 2 {
                        return Err(Thrown::user(format!(
                            "Allelic Depth (AD field) for Variant[{}:{}_{}->{}] Does not contain both a REF and an ALT value (only one value is present)!",
                            record.contig,
                            record.start,
                            record.reference().display_string() + "*",
                            record.alternate_alleles().first().map(|a| a.display_string()).unwrap_or_default()
                        )));
                    }
                }
                let tumor_af = tumor_g.and_then(|g| {
                    g.extended
                        .iter()
                        .find(|(k, _)| k == "AF")
                        .map(|(_, v)| v.format().unwrap_or_default())
                });
                let normal_g = record.genotypes.iter().find(|g| g.sample_name == normal);
                let normal_ad = normal_g.and_then(|g| g.ad.clone());
                let count = |ad: &Option<Vec<i32>>, at: usize| match ad {
                    Some(ad) => value_at(ad, at),
                    None => Ok(String::new()),
                };
                let (t_alt, t_ref) = (count(&tumor_ad, index + 1)?, count(&tumor_ad, 0)?);
                // `StringUtils.split`, which gives no empty piece.
                let tumor_f = match &tumor_af {
                    Some(af) => {
                        let values = af.split(',').filter(|value| !value.is_empty());
                        value_at(&values.collect::<Vec<_>>(), index)?
                    }
                    None => String::new(),
                };
                let (n_alt, n_ref) = (count(&normal_ad, index + 1)?, count(&normal_ad, 0)?);
                let (m1, m2) = match normal_g {
                    None => ("__UNKNOWN__".to_string(), "__UNKNOWN__".to_string()),
                    Some(g) if g.alleles.len() < 2 => {
                        ("__UNKNOWN__".to_string(), "__UNKNOWN__".to_string())
                    }
                    Some(g) => {
                        let bases = |i: usize| match_norm_allele(record, alternate, &g.alleles[i]);
                        (bases(0), bases(1))
                    }
                };
                vec![m1, m2, t_alt, t_ref, n_alt, n_ref, tumor_f]
            }
            _ => {
                let mut v = vec!["__UNKNOWN__".to_string(), "__UNKNOWN__".to_string()];
                v.extend(std::iter::repeat_n(String::new(), NAMES.len() - 2));
                v
            }
        };
        let fields: Vec<(String, String)> =
            NAMES.iter().map(|n| n.to_string()).zip(values).collect();
        out.push(fe::table(&fields, alternate, "MAF_COUNT_OUTPUT"));
    }
    Ok(out)
}

// ================================================================================================
// The two tools.
// ================================================================================================

/// The annotation defaults and overrides, as `KEY:VALUE` pairs in command-line order.
type AnnotationPairs = Vec<(String, String)>;

/// The settings both tools read off their shared argument collection.
fn factory_settings(
    parser: &Parser,
    segments: bool,
) -> Result<(FactorySettings, AnnotationPairs, AnnotationPairs), Thrown> {
    let mode = match scalar(parser, "transcript-selection-mode").as_deref() {
        Some("BEST_EFFECT") => fe::TranscriptSelectionMode::BestEffect,
        Some("ALL") => fe::TranscriptSelectionMode::All,
        _ => fe::TranscriptSelectionMode::Canonical,
    };
    let defaults_raw = arguments(parser, "annotation-default");
    let overrides_raw = arguments(parser, "annotation-override");
    let (user_transcripts, defaults, overrides) = if segments {
        let defaults = annotation_map(&defaults_raw)?;
        let overrides = annotation_map(&overrides_raw)?;
        (
            transcript_list(&arguments(parser, "transcript-list")),
            defaults,
            overrides,
        )
    } else {
        let user = transcript_list(&arguments(parser, "transcript-list"));
        let defaults = annotation_map(&defaults_raw)?;
        let overrides = annotation_map(&overrides_raw)?;
        (user, defaults, overrides)
    };
    let number = |name: &str, default: i32| {
        scalar(parser, name)
            .and_then(|v| v.parse::<i32>().ok())
            .unwrap_or(default)
    };
    Ok((
        FactorySettings {
            mode,
            user_transcripts,
            five_prime_flank: if segments {
                0
            } else {
                number("five-prime-flank-size", 5000)
            },
            three_prime_flank: if segments {
                0
            } else {
                number("three-prime-flank-size", 0)
            },
            splice_site_window: number("splice-site-window-size", 2),
            prefer_mane: flag(parser, "prefer-mane-transcripts"),
            segment_funcotation: segments,
            min_bases_for_segment: number("min-num-bases-for-segment-funcotation", 150),
            overrides: overrides.clone(),
            severities: fe::Severities::default(),
            lookahead: number("lookahead-cache-bp", 100_000),
        },
        defaults,
        overrides,
    ))
}

/// The data sources, the factories and the custom severities, in `onTraversalStart`'s order: the
/// engine sorts its sources by `datasourceComparator`.
fn start_engine(
    parser: &Parser,
    settings: &mut FactorySettings,
    warnings: &mut Warnings,
) -> Result<Vec<DataSource>, Thrown> {
    let reference_version = scalar(parser, "ref-version").unwrap_or_default();
    let directories = arguments(parser, "data-sources-path");
    let found = find_data_sources(&directories, &reference_version, warnings)?;
    let mut sources = create_factories(&found, settings)?;
    sources.sort_by(|a, b| {
        let gencode = |source: &DataSource| source.gencode().is_some();
        (gencode(b).cmp(&gencode(a))).then_with(|| {
            gatk_engine::java_hash::compare_strings(&a.info_string(), &b.info_string())
        })
    });
    if let Some(path) = argument(parser, "custom-variant-classification-order") {
        settings.severities = custom_severities(&path)?;
        for source in &mut sources {
            if let DataSource::Gencode(source) = source {
                source.factory.severities = settings.severities.clone();
            }
        }
    }
    Ok(sources)
}

/// `determineReferenceAndDatasourceCompatibility`: whether the variants, of a dictionary that is
/// B37's or not, go to the sources under HG19's contig names.
fn converts_to_hg19(parser: &Parser, b37: bool) -> bool {
    flag(parser, "force-b37-to-hg19-reference-contig-conversion")
        || (b37 && scalar(parser, "ref-version").as_deref() == Some("hg19"))
}

fn output_path(parser: &Parser) -> Result<String, Thrown> {
    argument(parser, "output").ok_or_else(|| {
        Thrown::command_line("Argument output was missing: Argument 'output' is required")
    })
}

/// The `##Funcotator Version` line and the `FUNCOTATION` declaration, after the header's own.
fn funcotator_header(
    lines: &[htsjdk_vcf::header::HeaderLine],
    samples: &[String],
    tool_lines: Vec<htsjdk_vcf::header::HeaderLine>,
    info: &str,
    fields: &[String],
) -> htsjdk_vcf::header::VcfHeader {
    use htsjdk_vcf::header::{Cardinality, HeaderLine, LineType};
    let mut all: Vec<HeaderLine> = lines.to_vec();
    all.extend(tool_lines);
    all.push(HeaderLine::Unstructured {
        key: "Funcotator Version".to_string(),
        value: format!("{} | {info}", crate::TOOLKIT_VERSION),
    });
    all.push(HeaderLine::Compound {
        key: "INFO".to_string(),
        id: "FUNCOTATION".to_string(),
        number: Cardinality::A,
        line_type: LineType::String,
        description: format!(
            "Functional annotation from the Funcotator tool.  Funcotation fields are: {}",
            fields.join("|")
        ),
        extra: Vec::new(),
    });
    let mut unique: Vec<HeaderLine> = Vec::new();
    for line in all {
        if !unique.contains(&line) {
            unique.push(line);
        }
    }
    htsjdk_vcf::header::VcfHeader {
        lines: unique,
        samples: samples.to_vec(),
    }
}

/// `FuncotateSegments`: a segment file annotated from a folder of data sources.
///
/// The folder is [`find_data_sources`]; the annotation is [`gatk_tools::funcotator_engine`]'s
/// segment path, which names the genes a segment overlaps and the exons its two ends fall in, the
/// ends placed on their transcripts as one-base variants carrying the START's reference base.
/// The runner is the `FeatureWalker` around it:
///
/// * **the segments are read in file order**, and `-L` keeps those it overlaps, given the file's
///   index;
/// * **each segment becomes a symbolic variant**: `<DEL>`, `<INS>`, `<COPY_NEUTRAL>` or `<*>` from
///   its call, its annotations renamed through `--alias-to-key-mapping`;
/// * **SEG output is two files**, the segments and `<output>.gene_list.txt`, and a segment at or
///   under the minimum length is refused by the gene list;
/// * **VCF and MAF output render the same funcotations** through the variant renderers.
pub fn funcotate_segments(parser: &Parser) -> Outcome {
    let _ = resolve_read_filters(parser, "FuncotateSegments")?;
    let segments_path = argument(parser, "segments").ok_or_else(|| {
        Thrown::command_line("Argument segments was missing: Argument 'segments' is required")
    })?;
    let output = output_path(parser)?;
    let reference_path = argument(parser, "reference").expect("a required argument");
    let segments_text = std::fs::read_to_string(&segments_path).map_err(|_| {
        Thrown::user(gatk_tools::read_walker_refusal::cannot_read(
            &segments_path,
            false,
        ))
    })?;
    let reference_header = reference_dictionary(parser)?.unwrap_or_default();
    let features: Vec<_> = index_dictionary(&segments_path).into_iter().collect();
    let intervals = feature_tool_startup(parser, &features, None)?;
    require_feature_index(&segments_path, intervals.as_deref())?;

    // `onTraversalStart`.
    if scalar(parser, "transcript-selection-mode").as_deref() == Some("ALL") {
        return Err(Thrown::non_user(
            "java.lang.IllegalArgumentException",
            "Cannot funcotate segments with the ALL transcript selection mode.  Please select another mode.",
        ));
    }
    let (mut settings, defaults, overrides) = factory_settings(parser, true)?;
    // `isSupportingSegmentFuncotation`: GENCODE's alone do.
    let mut sources = start_engine(parser, &mut settings, &mut Warnings::default())?;
    sources.retain(|source| source.gencode().is_some());
    let gencode: Vec<&GencodeSource> = sources.iter().filter_map(DataSource::gencode).collect();
    let mapping_raw = {
        let given = arguments(parser, "alias-to-key-mapping");
        let set = parser
            .definitions()
            .iter()
            .any(|d| d.long_name() == "alias-to-key-mapping" && d.has_been_set());
        if !set {
            vec![
                "MEAN_LOG2_COPY_RATIO:Segment_Mean".to_string(),
                "CALL:Segment_Call".to_string(),
                "sample:Sample".to_string(),
                "sample_id:Sample".to_string(),
                "NUM_POINTS_COPY_RATIO:Num_Probes".to_string(),
            ]
        } else {
            given
        }
    };
    let mapping = annotation_map(&mapping_raw)?;
    let rendering = Rendering::new(parser, &sources, &defaults, &overrides);
    let format = scalar(parser, "output-file-format").unwrap_or_default();
    // The best available dictionary is the reference's.
    let b37 = fe::is_b37_dictionary(&reference_header.sequences);
    let to_hg19 = converts_to_hg19(parser, b37);
    let reference = ReferenceBases::open(&reference_path, to_hg19)?;

    let mut tsv = fe::SimpleTsv::new(
        fe::SEG_ALIASES,
        &rendering.defaults,
        &rendering.overrides,
        &rendering.excluded,
        true,
    );
    let mut genes = fe::GeneList::new(
        &rendering.defaults,
        &rendering.overrides,
        &rendering.excluded,
        settings.min_bases_for_segment,
    );
    // `new VCFHeader()`, which has no line but its version's.
    let version = htsjdk_vcf::header::HeaderLine::Unstructured {
        key: "fileformat".to_string(),
        value: "VCFv4.2".to_string(),
    };
    let mut maf = rendering.maf(parser, "FuncotateSegments", vec![version]);
    let mut records: Vec<htsjdk_vcf::variant::VariantContext> = Vec::new();

    let mut parsed = parse_segments(&segments_text, &segments_path)?;
    parsed.retain(|segment| {
        in_traversal(
            intervals.as_deref(),
            &segment.contig,
            segment.start,
            segment.end,
        )
    });
    let hg19 = scalar(parser, "ref-version").as_deref() == Some("hg19");
    for segment in &parsed {
        let [source] = gencode[..] else {
            return Err(bad_input("Attempting to funcotate segments with more than one GENCODE datasource.  This is currently not supported.  Please post to the forum if you would like to see support for this.".to_string()));
        };
        let hg19_contig = fe::b37_to_hg19_contig(&segment.contig);
        // `makeFeatureInterval` goes by the reference's version alone.
        let query_contig = if hg19 { &hg19_contig } else { &segment.contig };
        let base = fe::Reference::bases(
            &reference,
            &segment.contig,
            segment.start as i64,
            segment.start as i64,
        );
        let reference_allele = fe::Allele(String::from_utf8_lossy(&base).to_string());
        let alternate =
            fe::Allele(fs::allele_of(fs::call_of(&segment.annotations_map())).to_string());
        // The attributes: END, then every annotation renamed through the mapping.
        let mut attributes: Vec<(String, String)> =
            vec![("END".to_string(), segment.end.to_string())];
        for (key, value) in &segment.annotations {
            let renamed = mapping
                .iter()
                .find(|(alias, _)| alias == key)
                .map(|(_, to)| to.clone())
                .unwrap_or_else(|| key.clone());
            attributes.retain(|(k, _)| *k != renamed);
            attributes.push((renamed, value.clone()));
        }
        let variant = fe::Variant {
            contig: segment.contig.clone(),
            start: segment.start,
            end: segment.end,
            reference: reference_allele.clone(),
            alternates: vec![alternate.clone()],
        };
        // The engine annotates the converted variant; the writers get the original.
        let converted = fe::Variant {
            contig: if to_hg19 {
                hg19_contig.clone()
            } else {
                segment.contig.clone()
            },
            ..variant.clone()
        };
        reference.check()?;
        let funcotations = source.funcotations(&converted, query_contig, &reference)?;
        let mut map = fe::FuncotationMap::no_transcript(&funcotations);
        let attribute = |name: &str| {
            attributes
                .iter()
                .find(|(k, _)| k == name)
                .map(|(_, v)| v.clone())
                .unwrap_or_default()
        };
        for transcript in map.transcripts() {
            let fields: Vec<(String, String)> = [
                "Segment_Mean",
                "Num_Probes",
                "Segment_Call",
                "Sample",
                "build",
            ]
            .iter()
            .map(|name| (name.to_string(), attribute(name)))
            .collect();
            map.add(
                &transcript,
                &[fe::table(&fields, &alternate, "FUNCOTATE_SEGMENTS")],
            );
        }
        match format.as_str() {
            "SEG" => {
                tsv.write(&segment.contig, segment.start, segment.end, &mut map)
                    .map_err(engine_thrown)?;
                let vc_string = segment_vc_string(&variant, &attributes);
                genes
                    .write(&variant, &vc_string, &map)
                    .map_err(engine_thrown)?;
            }
            "MAF" => {
                let counts = maf_count_fields(&variant.alternates, None, None)?;
                maf.write(&variant.alternates, counts, &mut map);
            }
            _ => {
                let value = fe::vcf_funcotation(
                    &variant.alternates,
                    None,
                    &map,
                    &rendering.manual,
                    &rendering.included,
                );
                let mut record = htsjdk_vcf::variant::VariantContext::new(
                    &segment.contig,
                    i64::from(segment.start),
                    vec![
                        htsjdk_vcf::allele::Allele::from_str(&reference_allele.0, true)
                            .map_err(|e| Thrown::user(format!("{e:?}")))?,
                        htsjdk_vcf::allele::Allele::from_str(&alternate.0, false)
                            .map_err(|e| Thrown::user(format!("{e:?}")))?,
                    ],
                );
                record.stop = i64::from(segment.end);
                let mut pairs = attributes.clone();
                pairs.push(("FUNCOTATION".to_string(), value));
                let order = segment_attribute_order(&segment.annotations, &mapping, &attributes)?;
                record.attributes = order
                    .iter()
                    .map(|key| {
                        let value = pairs
                            .iter()
                            .find(|(k, _)| k == key)
                            .map(|(_, v)| v.clone())
                            .unwrap_or_default();
                        let value = if key == "END" {
                            htsjdk_vcf::variant::Value::Int(value.parse().unwrap_or(0))
                        } else {
                            htsjdk_vcf::variant::Value::Str(value)
                        };
                        (key.clone(), value)
                    })
                    .collect();
                records.push(record);
            }
        }
    }

    // `closeTool`.
    match format.as_str() {
        "SEG" => {
            let segments_text = tsv.close().map_err(engine_thrown)?;
            write_file(&output, segments_text.as_bytes())?;
            let genes_text = genes.close().map_err(engine_thrown)?;
            write_file(
                &format!("{}.gene_list.txt", java_absolute_path(&output)),
                genes_text.as_bytes(),
            )?;
        }
        "MAF" => {
            let text = maf.close();
            write_file(&output, text.as_bytes())?;
        }
        _ => {
            let header = funcotator_header(
                &[],
                &[],
                default_tool_vcf_header_lines(parser, "FuncotateSegments"),
                &rendering.info,
                &rendering.included,
            );
            let mut header = header;
            apply_sites_only(parser, &mut header, &mut records);
            let rendered = write_vcf_honouring_lenient(parser, &header, &records)?;
            write_variant_output(parser, &output, &rendered)?;
        }
    }
    Ok(Some("true".to_string()))
}

/// The order the VCF encoder walks a segment's attributes in, which is a `HashMap`'s three times
/// over: the converter's builder (END, then the columns), the `Collectors.toMap` that renames them,
/// and the renderer's builder, which copies that map into one sized for it before it adds
/// `FUNCOTATION`. The encoder refuses the first undeclared key it meets in that order.
fn segment_attribute_order(
    annotations: &[(String, String)],
    mapping: &[(String, String)],
    attributes: &[(String, String)],
) -> Result<Vec<String>, Thrown> {
    use gatk_engine::java_hash::JavaHashMap;
    let crowded = |error| Thrown::non_user(PORT_LIMITATION, format!("{error:?}"));
    let mut converted: JavaHashMap<String, ()> = JavaHashMap::new();
    converted.insert("END".to_string(), ());
    for (key, _) in annotations {
        converted.insert(key.clone(), ());
    }
    converted.check().map_err(crowded)?;
    let mut renamed: JavaHashMap<String, ()> = JavaHashMap::new();
    for key in converted.keys() {
        let to = mapping
            .iter()
            .find(|(alias, _)| alias == key)
            .map(|(_, to)| to.clone())
            .unwrap_or_else(|| key.clone());
        renamed.insert(to, ());
    }
    renamed.check().map_err(crowded)?;
    // `new HashMap<>(map)`: the table sized for the map's own size over the load factor.
    let size = attributes.len();
    let mut copy: JavaHashMap<String, ()> =
        JavaHashMap::with_capacity((size as f32 / 0.75f32 + 1.0f32) as usize);
    for key in renamed.keys() {
        copy.insert(key.clone(), ());
    }
    copy.insert("FUNCOTATION".to_string(), ());
    copy.check().map_err(crowded)?;
    Ok(copy.keys().cloned().collect())
}

/// `VariantContext.toString()` for a segment: no source, no quality, sorted attributes.
fn segment_vc_string(variant: &fe::Variant, attributes: &[(String, String)]) -> String {
    let mut sorted = attributes.to_vec();
    sorted.sort();
    let position = if variant.start == variant.end {
        format!("{}:{}", variant.contig, variant.start)
    } else {
        format!("{}:{}-{}", variant.contig, variant.start, variant.end)
    };
    let mut alternates: Vec<String> = variant.alternates.iter().map(|a| a.0.clone()).collect();
    alternates.sort();
    let alleles = std::iter::once(format!("{}*", variant.reference.0))
        .chain(alternates)
        .collect::<Vec<_>>()
        .join(", ");
    format!(
        "[VC null @ {position} Q. of type=SYMBOLIC alleles=[{alleles}] attr={{{}}} GT=[] filters=",
        sorted
            .iter()
            .map(|(k, v)| format!("{k}={v}"))
            .collect::<Vec<_>>()
            .join(", ")
    )
}

/// One segment of the file: its locus and its annotations, in column order.
struct Segment {
    contig: String,
    start: i32,
    end: i32,
    annotations: Vec<(String, String)>,
}

impl Segment {
    fn annotations_map(&self) -> std::collections::BTreeMap<String, String> {
        self.annotations.iter().cloned().collect()
    }
}

/// `AnnotatedIntervalCodec` over a segment file: `@` lines skipped, the first other line the
/// columns, the locus columns found by the default config's names.
fn parse_segments(text: &str, path: &str) -> Result<Vec<Segment>, Thrown> {
    const CONTIG: [&str; 12] = [
        "CONTIG",
        "contig",
        "Chromosome",
        "chrom",
        "chromosome",
        "Chrom",
        "seqname",
        "seqnames",
        "CHROM",
        "target_contig",
        "segment_contig",
        "chr",
    ];
    const START: [&str; 14] = [
        "START",
        "start",
        "Start",
        "Start_Position",
        "start_position",
        "chromStart",
        "segment_start",
        "Start_position",
        "target_start",
        "Position",
        "position",
        "pos",
        "POS",
        "segment_start",
    ];
    const END: [&str; 16] = [
        "END",
        "end",
        "End",
        "End_Position",
        "end_position",
        "chromEnd",
        "segment_end",
        "End_position",
        "target_end",
        "stop",
        "Stop",
        "Position",
        "position",
        "pos",
        "POS",
        "segment_end",
    ];
    let mut lines = text.lines().filter(|line| !line.starts_with('@'));
    let Some(header) = lines.next() else {
        return Ok(Vec::new());
    };
    let columns: Vec<&str> = header.split('\t').collect();
    let find = |names: &[&str]| {
        names
            .iter()
            .find_map(|n| columns.iter().position(|c| c == n))
    };
    let (Some(contig), Some(start), Some(end)) = (find(&CONTIG), find(&START), find(&END)) else {
        return Err(Thrown::user(format!(
            "The segment file {path} has no contig, start or end column this port recognises."
        )));
    };
    let mut out = Vec::new();
    for line in lines {
        if line.is_empty() {
            continue;
        }
        let fields: Vec<&str> = line.split('\t').collect();
        let number = |i: usize| {
            fields
                .get(i)
                .and_then(|v| v.parse::<i32>().ok())
                .unwrap_or(0)
        };
        out.push(Segment {
            contig: fields.get(contig).unwrap_or(&"").to_string(),
            start: number(start),
            end: number(end),
            annotations: columns
                .iter()
                .enumerate()
                .filter(|(i, _)| *i != contig && *i != start && *i != end)
                .map(|(i, c)| (c.to_string(), fields.get(i).unwrap_or(&"").to_string()))
                .collect(),
        });
    }
    Ok(out)
}

/// `Funcotator`: a VCF annotated from a folder of data sources.
///
/// The folder is [`find_data_sources`]; the annotation is [`gatk_tools::funcotator_engine`]. The
/// runner is `onTraversalStart` and the `VariantWalker` around it:
///
/// * **the reference's dictionary must be a superset of the variants'**, unless validation is off;
/// * **SEG output is refused**, before the data sources are read;
/// * **a VCF that already carries a `Funcotator Version` line is refused** unless reannotating;
/// * **each record's funcotations are its GENCODE ones by transcript, then its own INFO fields**,
///   which the VCF rendering leaves out and the MAF rendering carries as columns;
/// * **filtered records are dropped** under `--remove-filtered-variants`.
pub fn funcotator(parser: &Parser) -> Outcome {
    let output = output_path(parser)?;
    // The records annotated and written as they are read, or, for whatever stops that, the file
    // read whole, which refuses in the reference's order.
    let is_maf = scalar(parser, "output-file-format").as_deref() == Some("MAF");
    let mut warnings = Warnings::default();
    let streamed = if is_maf {
        funcotator_maf_streamed(parser, &output, &mut warnings)
    } else {
        variants_streamed(parser, "Funcotator", Calls::Read, |input| {
            let walker = &input.walker;
            let file = &input.file;
            let run =
                FuncotatorRun::start(parser, &walker.input, &walker.text, file, &mut warnings);
            let mut run = run.ok()?;
            let header = run.header(parser, &file.header);
            Some((header, move |record| run.annotated(record).ok()))
        })
    };
    if let Some(written) = streamed {
        return written.map(|()| Some("true".to_string()));
    }
    let VariantWalkerStart {
        input,
        text,
        intervals,
        ..
    } = variant_walker_startup(parser, "Funcotator")?;
    let file = parsed_vcf(&input, &text)?;
    let kept = variants_in_traversal(&file.records, intervals.as_deref(), &input)?;
    let mut run = FuncotatorRun::start(parser, &input, &text, &file, &mut warnings)?;
    if is_maf {
        for record in kept {
            run.write_maf(record)?;
        }
        write_file(&output, run.maf.close().as_bytes())?;
    } else {
        let mut written: Vec<htsjdk_vcf::variant::VariantContext> = Vec::new();
        for record in kept {
            written.extend(run.annotated(record.clone())?);
        }
        let mut header = run.header(parser, &file.header);
        let keep = variant_output_filter(parser, intervals.as_deref())?;
        written.retain(|record| keep(record));
        apply_sites_only(parser, &mut header, &mut written);
        let rendered = write_vcf_honouring_lenient(parser, &header, &written)?;
        write_variant_output(parser, &output, &rendered)?;
    }
    Ok(Some("true".to_string()))
}

/// A MAF of the records as they are read, as [`variants_streamed`] answers.
fn funcotator_maf_streamed(
    parser: &Parser,
    output: &str,
    warnings: &mut Warnings,
) -> Option<Result<(), Thrown>> {
    use std::io::Write as _;
    let input = StreamedVariants::open(parser, "Funcotator", Calls::Read)?;
    let (walker, file) = (&input.walker, &input.file);
    let run = FuncotatorRun::start(parser, &walker.input, &walker.text, file, warnings);
    let mut run = run.ok()?;
    let path = std::path::Path::new(output);
    let (scratch, mut out) = Scratch::create(path).ok()?;
    input.each(|record| {
        run.write_maf(&record).ok()?;
        if run.maf.text.len() > 1 << 20 {
            out.write_all(run.maf.text.as_bytes()).ok()?;
            run.maf.text.clear();
        }
        Some(())
    })?;
    out.write_all(run.maf.close().as_bytes()).ok()?;
    let placed = scratch.put_in_place(path);
    Some(placed.map_err(|error| could_not_write(output, error)))
}

/// `Funcotator` from its `onTraversalStart` on: what `apply` needs of the arguments, the data
/// sources and the input's header.
struct FuncotatorRun {
    sources: Vec<DataSource>,
    reference: ReferenceBases,
    /// The sources go by HG19's contig names, and the input by B37's or not.
    to_hg19: bool,
    b37: bool,
    /// The INFO fields the header declares, in its order, which the input funcotations carry.
    info_fields: Vec<String>,
    remove_filtered: bool,
    pairs: Vec<(String, String)>,
    rendering: Rendering,
    maf: MafOutput,
}

impl FuncotatorRun {
    fn start(
        parser: &Parser,
        input: &str,
        text: &str,
        file: &htsjdk_vcf::reader::VcfFile,
        warnings: &mut Warnings,
    ) -> Result<Self, Thrown> {
        warnings.start();
        // `onTraversalStart`.
        let variants = Some(vcf_dictionary(text)).filter(|header| !header.sequences.is_empty());
        let variants = variants.or_else(|| index_dictionary(input));
        if !flag(parser, "disable-sequence-dictionary-validation") {
            let reference = reference_dictionary(parser)?.unwrap_or_default();
            let Some(variants) = &variants else {
                return Err(bad_input("Funcotator by default requires that the variant input have a sequence dictionary in its header. To disable this safety check, use argument --disable-sequence-dictionary-validation".to_string()));
            };
            gatk_tools::sequence_dictionary::validate(
                "Reference",
                &reference.sequences,
                "Driving Variants",
                &variants.sequences,
                true,
                false,
            )
            .map_err(|refusal| Thrown {
                failure: Failure::User,
                exception: refusal.java_class(),
                message: Some(refusal.message()),
            })?;
        }
        let format = scalar(parser, "output-file-format").unwrap_or_default();
        if format == "SEG" {
            return Err(Thrown::non_user(
                "java.lang.IllegalArgumentException",
                "This tool does not support segment output.  Please see FuncotateSegments.",
            ));
        }
        let (mut settings, defaults, overrides) = factory_settings(parser, false)?;
        let already = file.header.lines.iter().any(|line| {
            matches!(line, htsjdk_vcf::header::HeaderLine::Unstructured { key, .. } if key == "Funcotator Version")
        });
        if !flag(parser, "reannotate-vcf") && already {
            return Err(bad_input(format!(
                "Given VCF {input} has already been annotated!"
            )));
        }
        let sources = start_engine(parser, &mut settings, warnings)?;
        let rendering = Rendering::new(parser, &sources, &defaults, &overrides);
        let pairs = sample_pairs(&file.header);
        if format == "MAF" && pairs.len() > 1 {
            return Err(bad_input(format!(
                "Input files with more than one tumor normal pair are currently not supported.  Found: {}",
                pairs.iter().map(|(t, n)| format!("Tumor: {t}, Normal: {n}")).collect::<Vec<_>>().join("; ")
            )));
        }
        let maf = rendering.maf(parser, "Funcotator", file.meta_data_in_input_order());
        let b37 = variants.is_some_and(|variants| fe::is_b37_dictionary(&variants.sequences));
        let to_hg19 = converts_to_hg19(parser, b37);
        let reference_path = argument(parser, "reference").expect("a required argument");
        let reference = ReferenceBases::open(&reference_path, to_hg19)?;
        let info_lines = ds::info_lines(&file.header.lines);
        Ok(FuncotatorRun {
            sources,
            reference,
            to_hg19,
            b37,
            info_fields: (info_lines.into_iter())
                .map(|(id, ..)| id.to_string())
                .collect(),
            remove_filtered: flag(parser, "remove-filtered-variants"),
            pairs,
            rendering,
            maf,
        })
    }

    fn header(&self, parser: &Parser, header: &htsjdk_vcf::VcfHeader) -> htsjdk_vcf::VcfHeader {
        funcotator_header(
            &header.lines,
            &header.samples,
            default_tool_vcf_header_lines(parser, "Funcotator"),
            &self.rendering.info,
            &self.rendering.included,
        )
    }

    /// The record as the sources see it and their funcotations, or `None` for one left out.
    fn funcotations_of(
        &mut self,
        record: &htsjdk_vcf::variant::VariantContext,
    ) -> Result<Option<(fe::Variant, fe::FuncotationMap)>, Thrown> {
        if self.remove_filtered && record.filters.as_ref().is_some_and(|f| !f.is_empty()) {
            return Ok(None);
        }
        let variant = fe::Variant {
            contig: if self.to_hg19 {
                fe::b37_to_hg19_contig(&record.contig)
            } else {
                record.contig.clone()
            },
            start: record.start as i32,
            end: record.stop as i32,
            reference: fe::Allele(record.reference().display_string()),
            alternates: record
                .alternate_alleles()
                .iter()
                .map(|a| fe::Allele(a.display_string()))
                .collect(),
        };
        let mut of_genes = Vec::new();
        for source in self.sources.iter().filter_map(DataSource::gencode) {
            of_genes.extend(source.funcotations(&variant, &variant.contig, &self.reference)?);
        }
        let mut map = fe::FuncotationMap::from_gencode(of_genes);
        for source in &mut self.sources {
            let DataSource::Table(source) = source else {
                continue;
            };
            for transcript in map.transcripts() {
                let found = source.funcotations(record, &variant, map.get(&transcript))?;
                map.add(&transcript, &found);
            }
        }
        // `createFuncotations(vc, inputMetadata, INPUT_VCF)`: every attribute must be declared.
        let undeclared: Vec<String> = (record.attributes.iter())
            .map(|(key, _)| key.clone())
            .filter(|key| !self.info_fields.contains(key))
            .collect();
        if !undeclared.is_empty() {
            return Err(Thrown {
                failure: Failure::User,
                exception: "org.broadinstitute.hellbender.exceptions.UserException$MalformedFile",
                message: Some(format!(
                    "Unknown file is malformed: Not all attributes in the variant context appear in the metadata: {} .... Please add these attributes to the input metadata (e.g. VCF Header).",
                    undeclared.join(", ")
                )),
            });
        }
        Ok(Some((variant, map)))
    }

    /// The record with its `FUNCOTATION`. The input's own fields are left out of a VCF's.
    fn annotated(
        &mut self,
        mut record: htsjdk_vcf::variant::VariantContext,
    ) -> Result<Option<htsjdk_vcf::variant::VariantContext>, Thrown> {
        let Some((variant, map)) = self.funcotations_of(&record)? else {
            return Ok(None);
        };
        let value = fe::vcf_funcotation(
            &variant.alternates,
            attribute(&record, "FUNCOTATION").as_deref(),
            &map,
            &self.rendering.manual,
            &self.rendering.included,
        );
        // `getCorrectVariantContextForOutput`: B37's name again if the input's dictionary is.
        record.contig = queried_contig(self.to_hg19 && self.b37, &variant.contig);
        record.attributes.retain(|(k, _)| k != "FUNCOTATION");
        record.attributes.push((
            "FUNCOTATION".to_string(),
            htsjdk_vcf::variant::Value::Str(value),
        ));
        Ok(Some(record))
    }

    /// The record's MAF rows, whose funcotations are the sources' and then the input's own fields.
    fn write_maf(&mut self, record: &htsjdk_vcf::variant::VariantContext) -> Result<(), Thrown> {
        let Some((variant, mut map)) = self.funcotations_of(record)? else {
            return Ok(());
        };
        let input_fields: Vec<(String, String)> = (self.info_fields.iter())
            .map(|id| (id.clone(), attribute(record, id).unwrap_or_default()))
            .collect();
        let input_fields: Vec<fe::Funcotation> = (variant.alternates.iter())
            .map(|a| fe::table(&input_fields, a, "INPUT_VCF"))
            .collect();
        for transcript in map.transcripts() {
            map.add(&transcript, &input_fields);
        }
        let pair = self.pairs.first().map(|(t, n)| (t.as_str(), n.as_str()));
        let counts = maf_count_fields(&variant.alternates, Some(record), pair)?;
        self.maf.write(&variant.alternates, counts, &mut map);
        Ok(())
    }
}

/// `getAttributeAsString`.
fn attribute(record: &htsjdk_vcf::variant::VariantContext, name: &str) -> Option<String> {
    let found = record.attributes.iter().find(|(key, _)| key == name);
    found.map(|(_, value)| ds::value_text(value))
}

#[cfg(test)]
mod data_source_tests {
    use super::*;
    use htsjdk_vcf::header::HeaderLine;

    #[test]
    fn a_config_is_read_as_properties_are() {
        let text = b"# a comment\r\n ! another \\\nname = x \\\n   y \nxsv_delimiter=\\t\n\\=\\:\\ a : = b\n\
            unit \\u00e9\\\\\nlatin\xe9\nempty=\n";
        let read = java_properties(text).unwrap();
        let pairs: Vec<(&str, &str)> = read.iter().map(|(k, v)| (&**k, &**v)).collect();
        assert_eq!(
            pairs,
            [
                ("=: a", "= b"),
                ("empty", ""),
                ("latin\u{e9}", ""),
                ("name", "x y "),
                ("unit", "\u{e9}\\"),
                ("xsv_delimiter", "\t"),
            ]
        );
        assert!(java_properties(b"a = \\u12").is_none());
    }

    #[test]
    fn samples_are_paired_by_the_header_s_lines_first() {
        let mut header = htsjdk_vcf::VcfHeader {
            lines: Vec::new(),
            samples: ["TUMOR", "NORMAL", "MET"].map(String::from).to_vec(),
        };
        let pair = |tumor: &str, normal: &str| (tumor.to_string(), normal.to_string());
        let both = [pair("MET", "NORMAL"), pair("TUMOR", "NORMAL")];
        assert_eq!(sample_pairs(&header), both);
        for (key, value) in [("tumor_sample", "a"), ("normal_sample", "b")] {
            let (key, value) = (key.to_string(), value.to_string());
            header.lines.push(HeaderLine::Unstructured { key, value });
        }
        assert_eq!(sample_pairs(&header), [pair("a", "b")]);
        header.lines.remove(1);
        assert_eq!(sample_pairs(&header), [pair("a", "")]);
        header.lines.clear();
        header.samples = vec!["b".to_string(), "a".to_string()];
        assert_eq!(sample_pairs(&header), []);
        header.samples.pop();
        assert_eq!(sample_pairs(&header), [pair("b", "")]);
    }

    /// Three dates under which GATK's own set was read: apart in each order, and in one bucket.
    #[test]
    fn a_maf_s_own_lines_come_in_the_order_of_their_hash_codes() {
        let line = |key: &str, value: &str| (key.to_string(), value.to_string());
        for (date, first) in [
            ("December 23, 2026 at 2:36:51 PM CET", "source"),
            ("December 27, 2026 at 3:31:34 AM CET", "GATKCommandLine"),
            ("January 7, 2027 at 10:02:29 PM CET", "source"),
        ] {
            let source = HeaderLine::Unstructured {
                key: "source".to_string(),
                value: "Funcotator".to_string(),
            };
            let command_line = HeaderLine::Structured {
                key: "GATKCommandLine".to_string(),
                fields: vec![
                    line("ID", "Funcotator"),
                    line("CommandLine", "Funcotator --output x.maf"),
                    line("Version", "4.7.0.0"),
                    line("Date", date),
                ],
            };
            let ordered = in_hash_set_order(vec![source, command_line]);
            assert_eq!(ordered.len(), 2);
            assert!(
                ordered[0].render().starts_with(&format!("{first}=")),
                "{date}"
            );
        }
        assert!(in_hash_set_order(Vec::new()).is_empty());
    }

    /// Too old a version, transcripts without an index or a dictionary, and a name that is not a
    /// GTF's stop the start; a GTF without an index stops the first query.
    #[test]
    fn a_gencode_source_is_refused_for_what_it_lacks() {
        let dir = std::env::temp_dir().join(format!("gatk-rs-gencode-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let write = |name: &str, text: &str| std::fs::write(dir.join(name), text).unwrap();
        let version = |number: i32| {
            let rest = "##provider: GENCODE\n##contact: gencode\n##format: gtf\n##date:\n";
            write(
                "gencode.gtf",
                &format!("##description: version {number}\n{rest}"),
            );
        };
        let properties = [
            ("name", "Gencode"),
            ("version", "19"),
            ("ncbi_build_version", "hg19"),
            ("gencode_fasta_path", "t.fasta"),
        ];
        let source = |file: &str| FoundSource {
            config_path: dir.join("gencode.config"),
            properties: properties.map(|(k, v)| (k.into(), v.into())).into(),
            kind: fs::SourceType::Gencode,
            file: dir.join(file),
        };
        let settings = FactorySettings {
            mode: fe::TranscriptSelectionMode::All,
            user_transcripts: Vec::new(),
            five_prime_flank: 0,
            three_prime_flank: 0,
            splice_site_window: 2,
            prefer_mane: false,
            segment_funcotation: false,
            min_bases_for_segment: 150,
            overrides: Vec::new(),
            severities: fe::Severities::default(),
            lookahead: 0,
        };
        let created = |file: &str| create_factories(&[source(file)], &settings);
        let refused = |start: &str| {
            let message = created("gencode.gtf")
                .err()
                .and_then(|thrown| thrown.message);
            assert!(
                message.as_ref().is_some_and(|m| m.starts_with(start)),
                "{message:?}"
            );
        };
        write("t.fasta", "");
        version(18);
        refused("Error initializing feature reader for path file:///");
        version(19);
        refused("Fasta index file ");
        write("t.fasta.fai", "");
        refused("Fasta dict file ");
        write("t.dict", "");
        let indexed = || {
            created("gencode.gtf").ok().unwrap()[0]
                .gencode()
                .unwrap()
                .unindexed
                .is_none()
        };
        assert!(!indexed());
        write("gencode.gtf.idx", "");
        assert!(indexed());
        let compressed = created("gencode.gtf.gz").err().unwrap().message;
        assert!(compressed
            .unwrap()
            .ends_with("/gencode.gtf.gz because no suitable codecs found"));
        std::fs::remove_dir_all(&dir).unwrap();
    }
}

#[cfg(test)]
mod copy_hashed_tests {
    use super::{copy_hashed, extract_tar_gz};

    /// A copy longer than one buffer is the source and carries its digest; a destination that cannot
    /// be created refuses.
    #[test]
    fn the_copy_is_the_source_and_its_digest() {
        use sha2::Digest;
        let dir = std::env::temp_dir().join(format!("gatk-rs-copy-hashed-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let bytes: Vec<u8> = (0..3_000_000u32).map(|i| (i % 251) as u8).collect();
        let source = dir.join("source").display().to_string();
        let copy = dir.join("copy").display().to_string();
        std::fs::write(&source, &bytes).unwrap();
        let expected: String = sha2::Sha256::digest(&bytes)
            .iter()
            .map(|byte| format!("{byte:02X}"))
            .collect();
        assert_eq!(copy_hashed(&source, &copy).unwrap(), expected);
        assert!(std::fs::read(&copy).unwrap() == bytes);
        let nowhere = dir.join("missing/copy").display().to_string();
        assert!(copy_hashed(&source, &nowhere).is_err());
        std::fs::remove_dir_all(&dir).unwrap();
    }

    /// A name too long for its header, as GNU tar and as pax spell it, a link and a hard link; then
    /// an archive cut inside a file, and entries that lead out of the destination.
    #[test]
    fn the_archive_is_unpacked_from_its_stream() {
        use std::io::Write;
        use tar::EntryType;
        let root = std::env::temp_dir().join(format!("gatk-rs-extract-{}", std::process::id()));
        let dir = root.join("in");
        std::fs::create_dir_all(&dir).unwrap();
        let unpack = |bytes: &[u8], overwrite: bool| {
            let path = root.join("archive.tar.gz").display().to_string();
            let file = std::fs::File::create(&path).unwrap();
            let mut out = flate2::write::GzEncoder::new(file, flate2::Compression::fast());
            out.write_all(bytes).unwrap();
            out.finish().unwrap();
            extract_tar_gz(&path, &dir, overwrite)
        };
        let header = |kind: EntryType, size: usize| {
            let mut header = tar::Header::new_gnu();
            header.set_entry_type(kind);
            header.set_size(size as u64);
            header
        };
        let data: Vec<u8> = (0..700u32).map(|i| (i % 251) as u8).collect();
        let long = format!("ds/hg19/{}", "n".repeat(150));
        let mut tar = tar::Builder::new(Vec::new());
        let file = |name: &str, tar: &mut tar::Builder<Vec<u8>>| {
            tar.append_data(&mut header(EntryType::Regular, 700), name, &data[..])
                .unwrap()
        };
        file(&long, &mut tar);
        tar.append_pax_extensions([("path", "ds/hg19/pax".as_bytes())])
            .unwrap();
        file("cut-short", &mut tar);
        for (kind, name, target) in [
            (EntryType::Symlink, "ds/hg38", "hg19"),
            (EntryType::Link, "ds/hard", "ds/hg19/pax"),
        ] {
            tar.append_link(&mut header(kind, 0), name, target).unwrap();
        }
        let whole = tar.into_inner().unwrap();
        assert!(unpack(&whole, false).is_ok());
        for name in [long.as_str(), "ds/hg19/pax", "ds/hg38/pax", "ds/hard"] {
            assert!(std::fs::read(dir.join(name)).unwrap() == data, "{name}");
        }
        assert!(!dir.join("cut-short").exists());
        assert!(unpack(&whole, false).is_err());
        assert!(unpack(&whole, true).is_ok());
        assert!(unpack(&whole[..whole.len() - 3000], true).is_err());

        // `tar::Builder` writes none of these names itself.
        let entry = |kind: EntryType, name: &str, target: &str| {
            let mut header = header(kind, 0);
            let raw = header.as_gnu_mut().unwrap();
            raw.name[..name.len()].copy_from_slice(name.as_bytes());
            raw.linkname[..target.len()].copy_from_slice(target.as_bytes());
            header.set_cksum();
            header.as_bytes().to_vec()
        };
        let (file, link) = (EntryType::Regular, EntryType::Symlink);
        let outside = root.join("out");
        for entries in [
            vec![entry(file, "../out", "")],
            vec![entry(file, &outside.display().to_string(), "")],
            vec![entry(EntryType::Link, "a", "../archive.tar.gz")],
            vec![entry(link, "b", ".."), entry(file, "b/out", "")],
            vec![entry(link, "c", "ds/../.."), entry(file, "c/out", "")],
            // `d/up` is the destination itself, so `d/up/e` starts there and not two levels down.
            vec![
                entry(link, "d/up", ".."),
                entry(link, "d/up/e", "../"),
                entry(file, "e/out", ""),
            ],
            vec![entry(EntryType::Fifo, "f", "")],
        ] {
            assert!(unpack(&entries.concat(), true).is_err());
            assert!(!outside.exists());
        }
        std::fs::remove_dir_all(&root).unwrap();
    }
}
