//! Conformance for `SVAnnotate` against GATK 4.6.2.0, compared as every `PREDICTED_` field of
//! every record of every run.
//!
//! Golden from `tools/readfilter-conformance/SVAnnotateDump.java`.
//!
//! # What this suite is for
//!
//!  * **spanning and overlapping being different questions**, which is the whole duplication rule;
//!  * **one breakpoint in coding sequence with one in a UTR being LOF**;
//!  * **the start site being the transcript's END on the minus strand**;
//!  * **a breakend using the simple rule and then downgrading its LOF**, and producing two
//!    segments;
//!  * **a CNV being annotated as a duplication and then reclassified**;
//!  * **the promoter being inferred from a window**, and a promoter also being intergenic;
//!  * **two arguments being accepted and then crashing**;
//!  * **and the non-coding BED refusing the header its own documentation asks for.**

use gatk_corpus as corpus;
use gatk_tools::sv_annotate::{
    annotate_breakend, annotate_copy_number_variant, annotate_duplication,
    annotate_structural_variant, annotation_type_for_breakend, complex_annotation_intervals,
    complex_subtype, count_breakends_inside_feature, non_coding_tree, parse_complex_intervals,
    promoter_interval, segments_for_nearest_tss, sv_segments, AnnotateError, Annotation,
    ComplexSubtype, Feature, FeatureKind, GtfIntervalTrees, Interval, NonCodingElement, SvSegment,
    SvType, Transcript, Variant,
};

fn golden() -> String {
    corpus::read_golden(
        &std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/sv_annotate.txt.gz"),
    )
}

fn unescape(text: &str) -> String {
    text.replace("\\t", "\t").replace("\\n", "\n")
}

fn section(text: &str, kind: &str, name: &str) -> String {
    unescape(
        text.lines()
            .find_map(|line| line.strip_prefix(&format!("{kind}\t{name}=")))
            .unwrap_or_else(|| panic!("the golden carries {kind}/{name}")),
    )
}

fn refusal(text: &str, label: &str) -> (String, String) {
    let line = text
        .lines()
        .find_map(|line| line.strip_prefix(&format!("error\t{label}\t")))
        .unwrap_or_else(|| panic!("the golden carries error/{label}"));
    let (class, message) = line.split_once(':').expect("a class and a message");
    (class.to_string(), unescape(message))
}

/// The GTF the golden carries, read as one transcript per `transcript` line with the features that
/// follow it.
fn transcripts(text: &str) -> Vec<Transcript> {
    let mut out: Vec<Transcript> = Vec::new();
    for line in section(text, "gtf", "main").lines() {
        if line.is_empty() {
            continue;
        }
        let columns: Vec<&str> = line.split('\t').collect();
        let kind = match columns[2] {
            "transcript" => FeatureKind::Transcript,
            "exon" => FeatureKind::Exon,
            "CDS" => FeatureKind::Cds,
            "start_codon" => FeatureKind::StartCodon,
            "stop_codon" => FeatureKind::StopCodon,
            "UTR" => FeatureKind::Utr,
            // The gene record, which owns no features of its own.
            _ => continue,
        };
        let start: i32 = columns[3].parse().expect("a start");
        let end: i32 = columns[4].parse().expect("an end");
        if kind == FeatureKind::Transcript {
            let attributes = columns[8];
            let gene_name = attributes
                .split("gene_name \"")
                .nth(1)
                .and_then(|rest| rest.split('"').next())
                .expect("a gene name")
                .to_string();
            out.push(Transcript {
                gene_name,
                contig: columns[0].to_string(),
                start,
                end,
                negative_strand: columns[6] == "-",
                // `getAllFeatures` includes the transcript record itself.
                features: vec![Feature { kind, start, end }],
            });
        } else {
            out.last_mut()
                .expect("a transcript first")
                .features
                .push(Feature { kind, start, end });
        }
    }
    out
}

/// The BED the golden carries. BED is half-open, so a start of 10399 is base 10400.
fn non_coding(text: &str) -> Vec<NonCodingElement> {
    section(text, "bed", "main")
        .lines()
        .filter(|line| !line.is_empty())
        .map(|line| {
            let columns: Vec<&str> = line.split('\t').collect();
            NonCodingElement {
                name: columns[3].to_string(),
                interval: Interval {
                    contig: columns[0].to_string(),
                    start: columns[1].parse::<i32>().expect("a start") + 1,
                    end: columns[2].parse().expect("an end"),
                },
            }
        })
        .collect()
}

fn variants(text: &str) -> Vec<Variant> {
    section(text, "vcf", "input")
        .lines()
        .filter(|line| !line.starts_with('#') && !line.is_empty())
        .map(|line| {
            let columns: Vec<&str> = line.split('\t').collect();
            let info: Vec<(&str, &str)> = columns[7]
                .split(';')
                .filter_map(|part| part.split_once('='))
                .collect();
            let field = |key: &str| {
                info.iter()
                    .find(|(name, _)| *name == key)
                    .map(|(_, value)| *value)
            };
            Variant {
                id: columns[2].to_string(),
                contig: columns[0].to_string(),
                position: columns[1].parse().expect("a position"),
                end: field("END").expect("an end").parse().expect("an end"),
                sv_type: match field("SVTYPE").expect("a type") {
                    "DEL" => SvType::Del,
                    "DUP" => SvType::Dup,
                    "CNV" => SvType::Cnv,
                    "INS" => SvType::Ins,
                    "INV" => SvType::Inv,
                    "BND" => SvType::Bnd,
                    "CTX" => SvType::Ctx,
                    "CPX" => SvType::Cpx,
                    other => panic!("an unexpected type {other}"),
                },
                sv_length: field("SVLEN").expect("a length").parse().expect("a length"),
                contig2: field("CHR2").map(str::to_string),
                end2: field("END2").map(|value| value.parse().expect("a second position")),
                strands: field("STRANDS").map(str::to_string),
                complex_type: None,
                complex_intervals: Vec::new(),
            }
        })
        .collect()
}

/// One record's measured annotation: the id, its `PREDICTED_` fields, and whether the intergenic
/// flag was written.
#[derive(Debug, PartialEq, Eq)]
struct Measured {
    id: String,
    consequences: Vec<(String, Vec<String>)>,
    intergenic: bool,
}

fn measured(text: &str, label: &str) -> Vec<Measured> {
    section(text, "out", label)
        .lines()
        .filter(|line| !line.starts_with("#CHROM") && !line.is_empty())
        .map(|line| {
            let columns: Vec<&str> = line.split('\t').collect();
            let mut consequences = Vec::new();
            let mut intergenic = false;
            for part in columns[7].split(';') {
                if part == "PREDICTED_INTERGENIC" {
                    intergenic = true;
                    continue;
                }
                if let Some((key, value)) = part.split_once('=') {
                    if key.starts_with("PREDICTED_") {
                        consequences.push((
                            key.to_string(),
                            value.split(',').map(str::to_string).collect(),
                        ));
                    }
                }
            }
            Measured {
                id: columns[2].to_string(),
                consequences,
                intergenic,
            }
        })
        .collect()
}

fn rendered(annotation: &Annotation) -> Measured {
    Measured {
        id: annotation.id.clone(),
        consequences: annotation.consequences.clone(),
        intergenic: annotation.intergenic == Some(true),
    }
}

/// label, promoter window, maximum breakend length, GTF given, BED given.
fn runs() -> Vec<(&'static str, i32, i32, bool, bool)> {
    vec![
        ("default", 1000, -1, true, true),
        ("wide-promoter", 5000, -1, true, true),
        ("breakend-as-cnv", 1000, 1_000_000, true, true),
        ("gtf-only", 1000, -1, true, false),
        ("bed-only", 1000, -1, false, true),
        ("neither", 1000, -1, false, false),
    ]
}

#[test]
fn every_annotation_matches_the_golden() {
    let text = golden();
    let transcripts = transcripts(&text);
    let non_coding = non_coding(&text);
    let variants = variants(&text);
    let mut compared = 0;
    let bed = non_coding_tree(non_coding);
    for (label, window, max_breakend, have_gtf, have_bed) in runs() {
        let gtf = GtfIntervalTrees::new(transcripts.clone(), window).expect("a promoter window");
        let produced: Vec<Measured> = variants
            .iter()
            .map(|variant| {
                rendered(
                    &annotate_structural_variant(
                        variant,
                        have_gtf.then_some(&gtf),
                        have_bed.then_some(&bed),
                        max_breakend,
                    )
                    .unwrap_or_else(|error| panic!("{label}/{}: {}", variant.id, error.message())),
                )
            })
            .collect();
        assert_eq!(produced, measured(&text, label), "{label}");
        compared += 1;
    }
    assert_eq!(compared, 6, "the runs that wrote records");
}

/// `SVIntervalTree.put` keeps one value per interval: of two transcripts over the same bases the
/// GTF's last is annotated, and the exon the first alone has is an intron.
#[test]
fn the_last_transcript_over_an_interval_is_the_one_kept() {
    let transcript = |gene: &str, exons: &[(i32, i32)]| Transcript {
        gene_name: gene.to_string(),
        contig: "chr1".to_string(),
        start: 1000,
        end: 9000,
        negative_strand: false,
        features: std::iter::once((FeatureKind::Transcript, 1000, 9000))
            .chain(
                exons
                    .iter()
                    .map(|&(start, end)| (FeatureKind::Cds, start, end)),
            )
            .map(|(kind, start, end)| Feature { kind, start, end })
            .collect(),
    };
    let long = transcript("LONG", &[(1000, 1100), (5000, 5100), (8900, 9000)]);
    let short = transcript("SHORT", &[(1000, 1100), (8900, 9000)]);
    let deletion = Variant {
        id: "del".to_string(),
        contig: "chr1".to_string(),
        position: 4900,
        end: 5200,
        sv_type: SvType::Del,
        sv_length: 300,
        contig2: None,
        end2: None,
        strands: None,
        complex_type: None,
        complex_intervals: Vec::new(),
    };
    let consequences = |transcripts: Vec<Transcript>| {
        let gtf = GtfIntervalTrees::new(transcripts, 100).expect("a promoter window");
        annotate_structural_variant(&deletion, Some(&gtf), None, -1)
            .expect("an annotation")
            .consequences
    };
    let one =
        |consequence: &str, gene: &str| vec![(consequence.to_string(), vec![gene.to_string()])];
    assert_eq!(
        consequences(vec![long.clone(), short.clone()]),
        one("PREDICTED_INTRONIC", "SHORT")
    );
    assert_eq!(
        consequences(vec![short, long]),
        one("PREDICTED_LOF", "LONG")
    );
}

/// The four duplication answers over the same gene, differing only in where the two breakpoints
/// land.
#[test]
fn spanning_and_overlapping_are_different_questions() {
    let text = golden();
    let out = measured(&text, "default");
    let of = |id: &str| {
        out.iter()
            .find(|record| record.id == id)
            .expect(id)
            .consequences
            .iter()
            .find(|(key, _)| {
                key.starts_with("PREDICTED_")
                    && key != "PREDICTED_NONCODING_SPAN"
                    && key != "PREDICTED_NONCODING_BREAKPOINT"
            })
            .expect("a coding consequence")
            .0
            .clone()
    };
    assert_eq!(of("dup-span"), "PREDICTED_COPY_GAIN");
    assert_eq!(of("dup-int-exon"), "PREDICTED_INTRAGENIC_EXON_DUP");
    assert_eq!(of("dup-partial-exon"), "PREDICTED_PARTIAL_EXON_DUP");
    assert_eq!(of("dup-lof"), "PREDICTED_LOF");
    assert_eq!(of("dup-partial"), "PREDICTED_DUP_PARTIAL");

    // And the count that separates them: a variant CONTAINING a feature has no breakpoint inside
    // it, however much they overlap.
    let feature = Interval::new("chr1", 10300, 10400).expect("a feature");
    assert_eq!(
        count_breakends_inside_feature(&Interval::new("chr1", 10250, 10650).unwrap(), &feature),
        0,
        "spanned, so none inside"
    );
    assert_eq!(
        count_breakends_inside_feature(&Interval::new("chr1", 10350, 10650).unwrap(), &feature),
        1
    );
    assert_eq!(
        count_breakends_inside_feature(&Interval::new("chr1", 10320, 10380).unwrap(), &feature),
        2
    );
}

/// The same interval gives a duplication one answer and a CNV another, and an intronic one is left
/// alone because it is not in the reclassified set.
#[test]
fn a_cnv_is_annotated_as_a_duplication_and_then_reclassified() {
    let text = golden();
    let transcripts = transcripts(&text);
    let alpha = transcripts
        .iter()
        .find(|t| t.gene_name == "ALPHA")
        .expect("ALPHA");
    let exonic = Interval::new("chr1", 10350, 10450).expect("an interval");
    let intronic = Interval::new("chr1", 10420, 10480).expect("an interval");
    assert_eq!(
        annotate_duplication(&exonic, alpha, false),
        "PREDICTED_PARTIAL_EXON_DUP"
    );
    assert_eq!(
        annotate_copy_number_variant(&exonic, alpha),
        "PREDICTED_MSV_EXON_OVERLAP"
    );
    assert_eq!(
        annotate_duplication(&intronic, alpha, false),
        "PREDICTED_INTRONIC"
    );
    assert_eq!(
        annotate_copy_number_variant(&intronic, alpha),
        "PREDICTED_INTRONIC",
        "not in the reclassified set"
    );
}

/// The GTF codec puts the smaller coordinate in `start` whatever the strand, so the start site of a
/// minus-strand transcript is its END.
#[test]
fn the_start_site_is_the_end_on_the_minus_strand() {
    let text = golden();
    let transcripts = transcripts(&text);
    let beta = transcripts
        .iter()
        .find(|t| t.gene_name == "BETA")
        .expect("BETA");
    assert!(beta.negative_strand);
    assert_eq!(beta.transcription_start_site(), beta.end);
    assert_eq!(beta.transcription_start_site(), 21000);
    let alpha = transcripts
        .iter()
        .find(|t| t.gene_name == "ALPHA")
        .expect("ALPHA");
    assert_eq!(alpha.transcription_start_site(), alpha.start);

    // Which the golden shows as LOF at BETA's larger coordinate and only UTR at its smaller one.
    let out = measured(&text, "default");
    let keys = |id: &str| {
        out.iter()
            .find(|record| record.id == id)
            .expect(id)
            .consequences
            .iter()
            .map(|(key, _)| key.clone())
            .collect::<Vec<String>>()
    };
    assert_eq!(keys("del-tss-minus"), vec!["PREDICTED_LOF"]);
    assert_eq!(keys("del-end-minus"), vec!["PREDICTED_UTR"]);
}

/// It uses the SIMPLE rule rather than the deletion one, so it never picks up the start-site LOF,
/// and the LOF it does find is downgraded. It also produces two segments.
#[test]
fn a_breakend_downgrades_its_lof_and_produces_two_segments() {
    let text = golden();
    let transcripts = transcripts(&text);
    let alpha = transcripts
        .iter()
        .find(|t| t.gene_name == "ALPHA")
        .expect("ALPHA");
    let coding = Interval::new("chr1", 10350, 10350).expect("an interval");
    assert_eq!(
        annotate_breakend(&coding, alpha),
        "PREDICTED_BREAKEND_EXONIC"
    );

    // Two segments, which is how one record carries two consequences for one gene.
    let bnd = variants(&text)
        .into_iter()
        .find(|variant| variant.id == "bnd-dup")
        .expect("bnd-dup");
    assert_eq!(sv_segments(&bnd, -1).expect("segments").len(), 2);
    let out = measured(&text, "default");
    let record = out.iter().find(|r| r.id == "bnd-dup").expect("bnd-dup");
    assert_eq!(
        record
            .consequences
            .iter()
            .map(|(key, _)| key.clone())
            .collect::<Vec<String>>(),
        vec!["PREDICTED_BREAKEND_EXONIC", "PREDICTED_INTRONIC"]
    );

    // And with a maximum length given, the same record is read as a duplication instead.
    assert_eq!(annotation_type_for_breakend(&bnd, 1_000_000), SvType::Dup);
    assert_eq!(annotation_type_for_breakend(&bnd, -1), SvType::Bnd);
}

/// It is the window upstream of the start site, and it is only added for a gene with no coding
/// consequence. A promoter is also intergenic.
#[test]
fn the_promoter_is_inferred_from_a_window() {
    let text = golden();
    let transcripts = transcripts(&text);
    let alpha = transcripts
        .iter()
        .find(|t| t.gene_name == "ALPHA")
        .expect("ALPHA");
    assert_eq!(
        promoter_interval(alpha, 1000).expect("a promoter"),
        Interval::new("chr1", 9000, 9999).expect("an interval")
    );
    let beta = transcripts
        .iter()
        .find(|t| t.gene_name == "BETA")
        .expect("BETA");
    assert_eq!(
        promoter_interval(beta, 1000).expect("a promoter"),
        Interval::new("chr1", 21001, 22000).expect("an interval"),
        "upstream is the other way on the minus strand"
    );

    // A promoter overlap is also intergenic, and the window's width is what moves `far-upstream`.
    let default = measured(&text, "default");
    let wide = measured(&text, "wide-promoter");
    let record = |out: &[Measured], id: &str| {
        out.iter()
            .find(|record| record.id == id)
            .expect(id)
            .consequences
            .iter()
            .map(|(key, _)| key.clone())
            .collect::<Vec<String>>()
    };
    assert!(
        default
            .iter()
            .find(|r| r.id == "promoter")
            .expect("promoter")
            .intergenic
    );
    assert_eq!(record(&default, "promoter"), vec!["PREDICTED_PROMOTER"]);
    assert_eq!(
        record(&default, "far-upstream"),
        vec!["PREDICTED_NEAREST_TSS"]
    );
    assert_eq!(record(&wide, "far-upstream"), vec!["PREDICTED_PROMOTER"]);
}

/// Both declare themselves valid and then build an interval that ends one base before it starts.
#[test]
fn two_arguments_are_accepted_and_then_crash() {
    let text = golden();

    // --promoter-window-length 0, which passes its own minValue of 0.
    let transcripts = transcripts(&text);
    let alpha = transcripts
        .iter()
        .find(|t| t.gene_name == "ALPHA")
        .expect("ALPHA");
    let (class, message) = refusal(&text, "zero-promoter");
    assert_eq!(class, "java.lang.IllegalArgumentException");
    let produced = promoter_interval(alpha, 0).expect_err("an empty window");
    assert_eq!(produced.message(), message);
    assert_eq!(
        produced,
        AnnotateError::InvalidInterval {
            contig: "chr1".to_string(),
            start: 10000,
            end: 9999
        }
    );
    // A window of one is the smallest that works, which is what makes zero the boundary.
    assert!(promoter_interval(alpha, 1).is_ok());

    // A breakend carrying the conventional SVLEN of -1, which is <= any maximum.
    let (class, message) = refusal(&text, "bnd-no-length");
    assert_eq!(class, "java.lang.IllegalArgumentException");
    let bnd = Variant {
        id: "bnd-no-length".to_string(),
        contig: "chr1".to_string(),
        position: 10350,
        end: 10350,
        sv_type: SvType::Bnd,
        sv_length: -1,
        contig2: Some("chr1".to_string()),
        end2: Some(15000),
        strands: Some("+-".to_string()),
        complex_type: None,
        complex_intervals: Vec::new(),
    };
    assert_eq!(
        annotation_type_for_breakend(&bnd, 1_000_000),
        SvType::Del,
        "a length of -1 is under the maximum"
    );
    assert_eq!(
        sv_segments(&bnd, 1_000_000)
            .expect_err("an empty interval")
            .message(),
        message
    );
    // Without a maximum the same record is fine, which is what makes the argument the cause.
    assert!(sv_segments(&bnd, -1).is_ok());
}

/// A complex variant needs both of its fields and a translocation needs its second contig.
#[test]
fn the_three_missing_field_refusals() {
    let text = golden();
    let base = Variant {
        id: "cpx".to_string(),
        contig: "chr1".to_string(),
        position: 10300,
        end: 10400,
        sv_type: SvType::Cpx,
        sv_length: 101,
        contig2: None,
        end2: None,
        strands: None,
        complex_type: None,
        complex_intervals: Vec::new(),
    };
    for (label, variant, expected) in [
        (
            "cpx-no-intervals",
            Variant {
                complex_type: Some(ComplexSubtype::DelInv),
                ..base.clone()
            },
            AnnotateError::CpxWithoutIntervals,
        ),
        (
            "cpx-no-type",
            Variant {
                complex_intervals: vec!["DEL_chr1:10300-10400".to_string()],
                ..base.clone()
            },
            AnnotateError::CpxWithoutType,
        ),
        (
            "ctx-no-chr2",
            Variant {
                sv_type: SvType::Ctx,
                position: 10450,
                end: 10450,
                ..base.clone()
            },
            AnnotateError::CtxWithoutContig2,
        ),
    ] {
        let (class, message) = refusal(&text, label);
        assert_eq!(
            class, "org.broadinstitute.hellbender.exceptions.UserException",
            "{label}"
        );
        let produced = sv_segments(&variant, -1).expect_err(label);
        assert_eq!(produced, expected, "{label}");
        assert_eq!(produced.message(), message, "{label}");
    }
}

/// The argument documents itself as taking a BED "with header" and a header row is what it cannot
/// read.
#[test]
fn the_non_coding_bed_refuses_its_documented_header() {
    let text = golden();
    let (class, message) = refusal(&text, "bed-header");
    assert_eq!(class, "java.lang.NumberFormatException");
    assert_eq!(
        AnnotateError::NumberFormat {
            text: "start".to_string()
        }
        .message(),
        message
    );
    // The header row's second column is the one that fails, and the file underneath it parses.
    assert_eq!(non_coding(&text).len(), 3);
}

/// Nothing is written at all when neither reference file is given, not even the intergenic flag.
#[test]
fn without_a_gtf_there_is_no_intergenic_flag() {
    let text = golden();
    for record in measured(&text, "neither") {
        assert!(record.consequences.is_empty(), "{}", record.id);
        assert!(!record.intergenic, "{}", record.id);
    }
    for record in measured(&text, "bed-only") {
        assert!(!record.intergenic, "{}", record.id);
        assert!(
            record
                .consequences
                .iter()
                .all(|(key, _)| key.starts_with("PREDICTED_NONCODING_")),
            "{}",
            record.id
        );
    }
}

/// The segments of a subtype's `CPX_INTERVALS`, as the genes and then the nearest start sites are
/// asked for them.
fn complex(subtype: ComplexSubtype, items: &str) -> Result<[Vec<SvSegment>; 2], AnnotateError> {
    let items: Vec<String> = items.split(',').map(str::to_string).collect();
    let kept = complex_annotation_intervals(&parse_complex_intervals(&items)?, Some(subtype))?;
    let rest: Vec<SvSegment> = (kept.iter())
        .filter(|segment| segment.sv_type != SvType::Dup)
        .cloned()
        .collect();
    let nearest = segments_for_nearest_tss(&rest, Some(subtype))?;
    Ok([kept, nearest])
}

/// The `complexVariantIntervals` of GATK's `SVAnnotateEngineUnitTest`, and three more it does not
/// have: an inversion loses the ends that were duplicated beside it, and one that was inserted
/// elsewhere goes.
#[test]
fn a_complex_variant_is_annotated_by_the_segments_gatk_keeps() {
    use ComplexSubtype::*;
    let rows = [
        (DDup, "DUP_chr1:280-420", "Dup chr1:280-420"),
        (DDup, "INV_chr1:280-420,DUP_chr1:280-420", "Dup chr1:280-420"),
        (
            DupInv,
            "DUP_chr1:44355904-44356327,INV_chr1:44355904-44357498",
            "Dup chr1:44355904-44356327 Inv chr1:44356327-44357498",
        ),
        (
            DupInvDup,
            "DUP_chr1:247660974-248129213,INV_chr1:247660974-248587216,DUP_chr1:248520217-248587216",
            "Dup chr1:247660974-248129213 Dup chr1:248520217-248587216 Inv chr1:248129213-248520217",
        ),
        (
            DDupIDel,
            "DUP_chr2:131488885-131489335,INV_chr2:131488885-131489335,DEL_chr2:130185450-130185720",
            "Del chr2:130185450-130185720 Dup chr2:131488885-131489335",
        ),
        (
            DDupIDel,
            "DUP_chr3:95751919-95752156,DEL_chr3:95746923-95749272",
            "Del chr3:95746923-95749272 Dup chr3:95751919-95752156",
        ),
        (InsIDel, "DEL_chr3:60521333-60521483", "Del chr3:60521333-60521483"),
        (
            InsIDel,
            "INV_chr1:10-60,DEL_chr1:1100-1700,INS_chr1:10-60",
            "Del chr1:1100-1700",
        ),
        (
            DelInv,
            "DEL_chr2:120379742-120383130,INV_chr2:120383130-120384123",
            "Del chr2:120379742-120383130 Inv chr2:120383130-120384123",
        ),
        (
            InvDel,
            "INV_chr2:122719025-122719803,DEL_chr2:122719803-122724929",
            "Inv chr2:122719025-122719803 Del chr2:122719803-122724929",
        ),
        (
            DelInvDup,
            "DEL_chr2:54002577-54003019,INV_chr2:54003019-54006204,DUP_chr2:54006057-54006204",
            "Del chr2:54002577-54003019 Dup chr2:54006057-54006204 Inv chr2:54003019-54006057",
        ),
        (
            DupInvDel,
            "DUP_chr2:4157678-4157846,INV_chr2:4157678-4165085,DEL_chr2:4165085-4175888",
            "Dup chr2:4157678-4157846 Del chr2:4165085-4175888 Inv chr2:4157846-4165085",
        ),
        (
            DelInvDel,
            "DEL_chr2:62384663-62387814,INV_chr2:62387814-62388322,DEL_chr2:62388322-62390272",
            "Del chr2:62384663-62387814 Inv chr2:62387814-62388322 Del chr2:62388322-62390272",
        ),
        (
            complex_subtype("piDUP_RF").expect("a subtype no rule names"),
            "INV_chr1:20-30,DUP_chr1:5-9",
            "Dup chr1:5-9 Inv chr1:20-30",
        ),
        // Only the name up to the next underscore is read, and it is a whole contig.
        (InvDup, "DEL_chr1_KI270706v1_random:5-9", "Del chr1:1-2147483647"),
    ];
    for (subtype, items, expected) in rows {
        let [kept, _] = complex(subtype, items).expect(items);
        let kept: Vec<String> = (kept.iter())
            .map(|segment| format!("{:?} {}", segment.sv_type, segment.interval))
            .collect();
        assert_eq!(kept.join(" "), expected, "{subtype:?} {items}");
    }

    // One nearest start site, from the outer ends of what a deletion is part of.
    let [_, nearest] = complex(DelInvDup, "DEL_chr1:5-9,INV_chr1:10-20,DUP_chr1:18-20").unwrap();
    assert_eq!(nearest.len(), 1);
    assert_eq!(nearest[0].interval.to_string(), "chr1:5-18");

    let refused = [
        (
            DelInv,
            "DEL_chr1:5-9,INV_chr1:11-20",
            "The two intervals need to be contiguous: chr1:5-9 chr1:11-20",
        ),
        (
            InsIDel,
            "INS_chr1:5-9",
            "Index 0 out of bounds for length 0",
        ),
        (
            DupInv,
            "DUP_chr1:5-9,INV_chr1:11-20",
            "SimpleIntervaL::subtract(): The two intervals need to overlap: chr1:11-20, chr1:5-9",
        ),
        (
            DupInv,
            "DUP_chr1:5-9,INV_chr1:5-9",
            "SimpleIntervaL::subtract(): Interval to subtract chr1:5-9 cannot contain starting \
             interval chr1:5-9",
        ),
        (
            DDup,
            "DUP_chr1:5-x",
            "Problem parsing start/end value in interval string. Value was: x",
        ),
        (DDup, "DUP", "Index 1 out of bounds for length 1"),
    ];
    for (subtype, items, expected) in refused {
        assert_eq!(complex(subtype, items).unwrap_err().message(), expected);
    }
}
