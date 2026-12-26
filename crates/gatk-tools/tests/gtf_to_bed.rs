//! Conformance for `GtfToBed` against GATK 4.6.2.0, compared as the whole file it writes.
//!
//! Golden from `tools/readfilter-conformance/GtfToBedDump.java`.
//!
//! # What this suite is for
//!
//!  * **the one-based coordinates** of a file the tool calls a BED;
//!  * **a gene being as wide as its transcripts**, and `--use-basic-transcript` changing the gene
//!    rows because a transcript it drops never widens anything;
//!  * **`--sort-by-transcript` selecting rather than sorting**;
//!  * **the order**, which is the dictionary's contig index, then the start, then the key as a
//!    string;
//!  * **the two refusals**, one from the traversal and one from the comparator;
//!  * **and what the codec refuses** on the way there.

use gatk_corpus as corpus;
use gatk_tools::gtf_codec::GtfCodec;
use gatk_tools::gtf_to_bed::{no_dictionary, Rows};
use gatk_tools::main_entry::Thrown;

fn golden() -> String {
    corpus::read_golden(
        &std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/gtf_to_bed.txt.gz"),
    )
}

fn unescape(text: &str) -> String {
    text.replace("\\t", "\t").replace("\\n", "\n")
}

fn field(text: &str, prefix: &str) -> String {
    unescape(
        text.lines()
            .find_map(|line| line.strip_prefix(prefix))
            .unwrap_or_else(|| panic!("the golden carries {prefix}")),
    )
}

fn bed(text: &str, label: &str) -> String {
    field(text, &format!("bed\t{label}="))
}

fn refusal(text: &str, label: &str) -> String {
    text.lines()
        .find_map(|line| line.strip_prefix(&format!("error\t{label}\t")))
        .expect("the golden carries the refusal")
        .to_string()
}

/// The contigs of a `.dict`, in the order it declares them.
fn dictionary(text: &str, name: &str) -> Vec<String> {
    field(text, &format!("dict\t{name}="))
        .lines()
        .filter(|line| line.starts_with("@SQ"))
        .map(|line| {
            line.split('\t')
                .find_map(|field| field.strip_prefix("SN:"))
                .expect("a sequence name")
                .to_string()
        })
        .collect()
}

/// The tool over the annotation of the golden, which the TOOL's own reader decodes.
fn run(
    gtf: &str,
    dictionary: &[String],
    by_transcript: bool,
    use_basic: bool,
) -> Result<String, Thrown> {
    let mut codec = GtfCodec::open("annotation.gtf", gtf)?;
    let mut rows = Rows::default();
    rows.walk(codec.genes(gtf.lines()), use_basic)?;
    rows.bed(dictionary, by_transcript)
}

fn words(error: &Thrown) -> String {
    let message = error.message.as_deref().unwrap_or_default();
    format!("{}:{message}", error.exception)
}

fn check(text: &str, label: &str, by_transcript: bool, use_basic: bool) {
    let gtf = field(text, "input\tannotation=");
    let dict = dictionary(text, "gtf");
    assert_eq!(
        run(&gtf, &dict, by_transcript, use_basic).expect("an output"),
        bed(text, label),
        "{label}"
    );
}

#[test]
fn gene_rows_are_one_based_and_as_wide_as_their_transcripts() {
    let text = golden();
    check(&text, "genes", false, false);
    // The gene line said 100 200; its transcript reaches 50 250, and that is the row.
    assert!(bed(&text, "genes").starts_with("chr1\t50\t250\tbeta\n"));
}

#[test]
fn transcript_rows_carry_the_id_after_a_comma() {
    let text = golden();
    check(&text, "transcripts", true, false);
    assert!(bed(&text, "transcripts").contains("beta,TX_B1.1"));
}

#[test]
fn the_basic_flag_changes_the_gene_rows_too() {
    let text = golden();
    check(&text, "genes-basic-only", false, true);
    check(&text, "transcripts-basic-only", true, true);
    // gamma's only transcript is not basic, so with the flag on nothing widens it.
    assert!(bed(&text, "genes").contains("chr1\t300\t500\tgamma"));
    assert!(bed(&text, "genes-basic-only").contains("chr1\t300\t400\tgamma"));
}

#[test]
fn two_features_at_one_position_are_ordered_by_their_keys() {
    let text = golden();
    let genes = bed(&text, "genes");
    let rows: Vec<&str> = genes.lines().collect();
    // GENE_A.1 before GENE_C.1, both starting at 300.
    let alpha = rows
        .iter()
        .position(|row| row.ends_with("alpha"))
        .expect("alpha");
    let gamma = rows
        .iter()
        .position(|row| row.ends_with("gamma"))
        .expect("gamma");
    assert!(alpha < gamma);
}

#[test]
fn the_dictionary_is_required() {
    let error = no_dictionary();
    assert!(error.is_user());
    assert_eq!(words(&error), refusal(&golden(), "no-dictionary"));
}

#[test]
fn a_contig_the_dictionary_does_not_know_is_refused_by_the_comparator() {
    let text = golden();
    let gtf = field(&text, "input\tannotation=");
    let error = run(&gtf, &dictionary(&text, "chr1only"), false, false).expect_err("a refusal");
    assert!(!error.is_user());
    assert_eq!(words(&error), refusal(&text, "unknown-contig"));
}

/// A line of `kind` over `span` whose ninth column is `fields`.
fn line(kind: &str, span: &str, fields: &str) -> String {
    let (start, end) = span.split_once('-').expect("a span");
    format!("chr1\tHAVANA\t{kind}\t{start}\t{end}\t.\t+\t.\t{fields}\n")
}

const GENE: &str = "gene_id \"g\"; gene_type \"t\"; gene_name \"n\";";
const TRANSCRIPT: &str = "gene_id \"g\"; transcript_id \"x\"; gene_name \"n\"; tag \"basic\";";

/// What the codec refuses, and what it reads otherwise than line by line. The answers are GATK
/// 4.7.0.0's by its source.
#[test]
fn a_gene_is_read_and_refused_as_the_codec_does() {
    let dictionary = ["chr1".to_string()];
    let gene = || line("gene", "10-90", GENE);
    let transcript = || line("transcript", "20-95", TRANSCRIPT);
    let exon = || line("exon", "20-60", TRANSCRIPT);
    let whole = || gene() + &transcript() + &exon();
    let next = whole().replace("\"g\"", "\"h\"").replace("\"x\"", "\"y\"");
    const FILE: &str = "UserException$MalformedFile:Unknown file is malformed: ";
    const ILLEGAL: &str = "IllegalArgumentException:";
    let null = |call: &str, what: &str| {
        let package = "org.broadinstitute.hellbender.utils.codecs.gtf.Gencode";
        format!(
            "NullPointerException:Cannot invoke \"{package}{}\" because {what} is null",
            call.replace("(Gtf", &format!("({package}Gtf"))
        )
    };
    let unread = "Found an invalid number of columns in the given GTF file on line";
    let cases = [
        (whole(), Ok("chr1\t10\t95\tn\n")),
        (whole() + &next, Ok("chr1\t10\t95\tn\nchr1\t10\t95\tn\n")),
        // A comment loses the gene around it, the one after it is read.
        (
            gene() + &transcript() + "##\n" + &next,
            Ok("chr1\t10\t95\tn\n"),
        ),
        // A second transcript is as good an end as an exon.
        (
            gene() + &transcript() + &transcript(),
            Ok("chr1\t10\t95\tn\n"),
        ),
        // `GENE` is a gene, and its lines take their quotes or not.
        (
            whole().replace("gene\t1", "GENE\t1").replace("\"n\"", "n"),
            Ok("chr1\t10\t95\tn\n"),
        ),
        (
            whole() + "\n",
            Err(format!("{FILE}{unread} 4 - Given: 1 Expected: 9 : ")),
        ),
        (
            "#!v\n".to_string() + &whole() + "# end\n",
            Err(format!("{FILE}{unread} 5 - Given: 1 Expected: 9 : # end")),
        ),
        (
            whole().replace("20\t60", "20\t6o"),
            Err(format!(
                "{FILE}Cannot read integer value for start/end position!"
            )),
        ),
        (
            whole().replace("20\t60", "60\t20"),
            Err(format!(
                "{ILLEGAL}Invalid interval. Contig:chr1 start:60 end:20"
            )),
        ),
        (
            whole().replace("exon\t", "five_prime_utr\t"),
            Err(format!("{ILLEGAL}Unexpected value: five_prime_utr")),
        ),
        (
            whole().replace('+', "?"),
            Err(format!("{ILLEGAL}Unexpected value: ?")),
        ),
        (
            whole().replace("+\t.", "+\t3"),
            Err(format!("{ILLEGAL}Unexpected value: 3")),
        ),
        (
            whole().replace("tag ", "tag"),
            Err(format!(
                "{FILE}Extraneous optional field data - not in a key/value pair:  tag\"basic\""
            )),
        ),
        (
            whole().replace("basic", "very basic"),
            Err(
                "UserException:Expected a key/value pair but found several values tag/very basic"
                    .to_string(),
            ),
        ),
        (
            whole() + &line("CDS", "20-60", "exon_number 1.5"),
            Err(format!(
                "{FILE}Could not convert field value into integer: 1.5"
            )),
        ),
        (
            whole() + &line("CDS", "20-30", "") + &line("CDS", "40-50", ""),
            Err(format!(
                "{ILLEGAL}Attempting to set cds, but it already contains a value!"
            )),
        ),
        (
            gene() + &transcript(),
            Err(format!("{FILE}Decoded feature is not valid: null")),
        ),
        (
            whole().replace("gene_type \"t\"; ", "level 2; ont \"7\"; "),
            Err(format!(
                "{FILE}Decoded feature is not valid: {}",
                whole()
                    .replace(
                        "gene_type \"t\"; gene_name \"n\";",
                        "gene_name \"n\"; level 2; ont 7;"
                    )
                    .trim_end()
            )),
        ),
        (
            exon(),
            Err(
                "GATKException$ShouldNeverReachHereException:Aggregated data left over after \
                 parsing complete: Exons: 1 ; LeafFeatures: 0"
                    .to_string(),
            ),
        ),
        (
            gene() + &next,
            Err(null(
                "GtfTranscriptFeature.getAllFeatures()",
                "\"transcript\"",
            )),
        ),
        (
            gene() + &exon(),
            Err(null(
                "GtfTranscriptFeature.addExon(GtfExonFeature)",
                "\"transcript\"",
            )),
        ),
        (
            transcript() + &transcript(),
            Err(null(
                "GtfGeneFeature.addTranscript(GtfTranscriptFeature)",
                "\"gene\"",
            )),
        ),
        (
            whole().replacen("gene_id \"g\"", "gene_id \"other\"", 1),
            Err(
                "NullPointerException:Cannot invoke \"org.broadinstitute.hellbender.tools.walkers.\
                 conversion.GtfInfo.getStart()\" because the return value of \
                 \"java.util.Map.get(Object)\" is null"
                    .to_string(),
            ),
        ),
        // The reader is a gene ahead of the tool, so what it refuses comes first.
        (
            gene() + &next + "x\n",
            Err(format!("{FILE}{unread} 5 - Given: 1 Expected: 9 : x")),
        ),
    ];
    for (gtf, expected) in cases {
        let found = run(&gtf, &dictionary, false, false).map_err(|error| words(&error));
        match expected {
            Ok(bed) => assert_eq!(found.as_deref(), Ok(bed), "{gtf}"),
            Err(end) => {
                let found = found.expect_err(&gtf);
                assert!(found.ends_with(&end), "{found:?} is not {end:?}");
            }
        }
    }
}

/// A GENCODE file is told by its name and its five header lines, and asks more of a gene.
#[test]
fn a_gencode_file_asks_what_its_version_wrote() {
    let gtf = |version: &str, gene: &str| {
        format!(
            "##description: evidence, version {version} (Ensembl 1)\n##provider: GENCODE\n\
             ##contact: gencode-help@ebi.ac.uk\n##format: gtf\n##date: 2023-01-01\n{}{}",
            line("gene", "1-9", gene),
            line("transcript", "1-9", TRANSCRIPT) + &line("exon", "1-9", TRANSCRIPT),
        )
    };
    let read = |name: &str, text: &str| {
        let mut codec = GtfCodec::open(name, text)?;
        codec
            .genes(text.lines())
            .collect::<Result<Vec<_>, _>>()
            .map(|genes| genes.len())
    };
    let old = GENE.to_string() + " gene_status \"s\"; transcript_status \"s\";";
    let oldest =
        old.clone() + " transcript_id \"g\"; transcript_type \"t\"; transcript_name \"n\";";
    for (name, version, gene, valid) in [
        ("gencode.v43.gtf", "43", GENE, true),
        ("gencode.v25.gtf", "25", GENE, false),
        ("gencode.v25.gtf", "25", &old, true),
        ("Gencode.v19.gtf", "19", &old, false),
        ("Gencode.v19.gtf", "19", &oldest, true),
        // The other codec takes what this one leaves.
        ("genes.gtf", "19", GENE, true),
        ("gencode.v19.gtf", "x", GENE, true),
    ] {
        let found = read(name, &gtf(version, gene));
        assert_eq!(found.is_ok(), valid, "{name} {found:?}");
    }
    let source = gtf("43", GENE).replace("HAVANA", "ena");
    assert!(read("gencode.gtf", &source).is_err() && read("genes.gtf", &source).is_ok());
    let early = read("gencode.v18.gtf", &gtf("18", &oldest)).expect_err("a version too old");
    assert_eq!(
        early.message.as_deref(),
        Some(
            "Unknown file is malformed: GENCODE GTF Header line 1 has an out-of-date (< v19 \
             version number (18): ##description: evidence, version 18 (Ensembl 1)"
        )
    );
}
