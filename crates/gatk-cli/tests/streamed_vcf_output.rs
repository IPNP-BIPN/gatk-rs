//! What a VCF read and written as its records come has in common with one held whole: a `.bcf`
//! output is BCF, an empty element of an INFO list is `.` (decision 0056), a genotype the codec
//! refuses is refused though nobody asked for it, and `--mask` takes any file with features.

const INPUT: &str = "##fileformat=VCFv4.2\n\
##INFO=<ID=DP,Number=1,Type=Integer,Description=\"d\">\n\
##INFO=<ID=EMP,Number=.,Type=String,Description=\"e\">\n\
##contig=<ID=chr1,length=1000>\n\
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
chr1\t10\t.\tA\tC\t50\t.\tDP=3;EMP=a,,b\n\
chr1\t20\t.\tA\tC\t50\t.\tDP=9;EMP=a,b\n";

/// VariantFiltration over [`INPUT`], written to a file of this name.
fn filtered(name: &str) -> Vec<u8> {
    let dir = std::env::temp_dir().join(format!("gatk-cli-streamed-vcf-{name}"));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).expect("a scratch directory");
    std::fs::write(dir.join("in.vcf"), INPUT).expect("the input");
    let path = |name: &str| dir.join(name).to_string_lossy().to_string();
    let args = [
        "VariantFiltration",
        "-V",
        &path("in.vcf"),
        "--filter-expression",
        "DP < 5",
        "--filter-name",
        "low",
        "-O",
        &path(name),
    ]
    .map(str::to_string);
    let outcome = gatk_cli::run(&args);
    assert_eq!(outcome.status, 0, "{}", outcome.stderr);
    assert!(
        !std::fs::read_dir(&dir)
            .expect("the directory")
            .any(|file| file
                .expect("a file")
                .file_name()
                .to_string_lossy()
                .contains("partial")),
        "a partial file is left"
    );
    std::fs::read(dir.join(name)).expect("the output")
}

#[test]
fn a_bcf_output_is_bcf() {
    assert!(filtered("out.bcf").starts_with(b"BCF\x02"));
}

#[test]
fn an_empty_list_element_is_written_as_missing() {
    let text = String::from_utf8(filtered("out.vcf")).expect("text");
    let infos: Vec<&str> = (text.lines())
        .filter(|line| !line.starts_with('#'))
        .map(|line| line.split('\t').nth(7).expect("an INFO"))
        .collect();
    assert_eq!(infos, ["DP=3;EMP=a,.,b", "DP=9;EMP=a,b"]);
}

/// A fresh directory, and the path of a name in it.
fn scratch(name: &str) -> impl Fn(&str) -> String {
    let dir = std::env::temp_dir().join(format!("gatk-cli-streamed-vcf-{name}"));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).expect("a scratch directory");
    std::fs::write(dir.join("in.vcf"), INPUT).expect("the input");
    move |name| dir.join(name).to_string_lossy().to_string()
}

fn run(args: &[&str]) -> (i32, String) {
    let args: Vec<String> = args.iter().map(|arg| arg.to_string()).collect();
    let outcome = gatk_cli::run(&args);
    (outcome.status, outcome.stderr)
}

/// The columns of a VCF's records.
fn columns(path: &str) -> Vec<Vec<String>> {
    let text = std::fs::read_to_string(path).unwrap_or_default();
    let records = text.lines().filter(|line| !line.starts_with('#'));
    records
        .map(|line| line.split('\t').map(str::to_string).collect())
        .collect()
}

/// Two samples and two records, the second at `position` with this genotype.
fn genotyped(samples: &str, position: i32, genotype: &str) -> String {
    format!(
        "##fileformat=VCFv4.2\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"g\">\n\
         ##contig=<ID=chr1,length=1000>\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{samples}\n\
         chr1\t10\t.\tA\tC\t50\t.\t.\tGT\t0/1\t0/1\n\
         chr1\t{position}\t.\tA\tC\t50\t.\t.\tGT\t{genotype}\t0/1\n"
    )
}

/// htsjdk parses the genotypes as it reads when the samples are not in alphabetical order, and
/// leaves them unread otherwise. The record is one a tool asks for, lies between two it does, or is
/// the one that ends the query of an interval.
#[test]
fn a_bad_genotype_is_refused_where_the_samples_are_unsorted() {
    let path = scratch("bad-genotype");
    let (input, bad, out) = (path("in.vcf"), path("bad.vcf"), path("out.vcf"));
    for position in [15, 20] {
        for (samples, status) in [("b\ta", 3), ("a\tb", 0)] {
            std::fs::write(&bad, genotyped(samples, position, "0/7")).expect("an input");
            assert_eq!(run(&["IndexFeatureFile", "-I", &bad]).0, 0);
            for (args, source) in [
                (&["MakeSitesOnlyVcf", "-I", &bad][..], "file://"),
                (&["SelectVariants", "-V", &input, "--concordance", &bad], ""),
                (&["VariantAnnotator", "-V", &input, "--dbsnp", &bad], ""),
                (&["VariantFiltration", "-V", &bad, "-L", "chr1:1-12"], ""),
                (
                    &[
                        "VariantFiltration",
                        "-V",
                        &input,
                        "--mask",
                        &bad,
                        "--mask-name",
                        "M",
                    ],
                    "",
                ),
            ] {
                let (ran, stderr) = run(&[args, &["-O", &out]].concat());
                let tool = args[0];
                assert_eq!(ran, status, "{tool} {samples} {position}: {stderr}");
                let refusal = format!(
                    "htsjdk.tribble.TribbleException$InternalCodecException: The allele with \
                     index 7 is not defined in the REF/ALT columns in the record, for input \
                     source: {source}{bad}\n"
                );
                assert_eq!(stderr.contains(&refusal), status == 3, "{tool}: {stderr}");
                if tool == "MakeSitesOnlyVcf" && status == 0 {
                    let widths: Vec<usize> = columns(&out).iter().map(Vec::len).collect();
                    assert_eq!(widths, [8, 8]);
                }
            }
        }
    }
}

/// `--warn-on-errors` keeps going past what the validation finds, and not past a genotype that
/// cannot be built.
#[test]
fn a_negative_allele_index_ends_a_validation_that_only_warns() {
    let path = scratch("negative-index");
    let bad = path("bad.vcf");
    for samples in ["b\ta", "a\tb"] {
        std::fs::write(&bad, genotyped(samples, 20, "0/-1")).expect("an input");
        let (status, stderr) = run(&["ValidateVariants", "-V", &bad, "--warn-on-errors"]);
        assert_eq!(status, 3, "{samples}: {stderr}");
        let refusal = "java.lang.IndexOutOfBoundsException: Index -1 out of bounds for length 2";
        assert!(stderr.contains(refusal), "{samples}: {stderr}");
    }
}

/// Three features in the formats GATK's codecs read, the first over [`INPUT`]'s second record and
/// the others further from it than a query reads.
fn features(format: &str) -> String {
    let (head, line): (&str, fn(i32) -> String) = match format {
        "vcf" => (
            "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=1000>\n\
             #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n",
            |at| format!("chr1\t{at}\t.\tAC\tA\t50\t.\t.\n"),
        ),
        "bed" => ("", |at| format!("chr1\t{}\t{}\n", at - 1, at + 1)),
        "interval_list" => ("@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:1000000\n", |at| {
            format!("chr1\t{at}\t{}\t+\tx\n", at + 1)
        }),
        "table" => ("HEADER a\n", |at| format!("chr1:{at}-{} x\n", at + 1)),
        "gff3" => ("##gff-version 3.1.25\n", |at| {
            format!("chr1\tx\tgene\t{at}\t{}\t.\t+\t.\tID=g{at}\n", at + 1)
        }),
        _ => unreachable!("{format}"),
    };
    head.to_string() + &[20, 500_000, 900_000].map(line).concat()
}

/// The index GATK's `IndexFeatureFile` gives a text file of three features on chr1.
fn index(path: &str, text: &str) {
    use htsjdk_tribble::index::{TribbleIndex, LINEAR, VERSION};
    use htsjdk_tribble::index_write::{Feature, LinearIndexCreator};
    let mut creator = LinearIndexCreator::new(16_000);
    let lines: Vec<&str> = text.split_inclusive('\n').collect();
    let mut offset: usize = lines
        .iter()
        .take(lines.len() - 3)
        .map(|line| line.len())
        .sum();
    for (line, start) in lines[lines.len() - 3..].iter().zip([20, 500_000, 900_000]) {
        let feature = Feature {
            contig: "chr1".to_string(),
            start,
            end: start + 1,
        };
        creator.add_feature(&feature, offset as i64);
        offset += line.len();
    }
    let index = TribbleIndex {
        index_type: LINEAR,
        version: VERSION,
        indexed_path: format!("file://{path}"),
        indexed_file_size: offset as i64,
        indexed_file_timestamp: 0,
        indexed_file_md5: String::new(),
        flags: 0,
        properties: Vec::new(),
        contigs: (creator.finalize(offset as i64, Vec::new())).expect("the blocks"),
        interval_contigs: Vec::new(),
    };
    std::fs::write(format!("{path}.idx"), index.write().expect("an index")).expect("the index");
}

/// `VariantFiltration --mask` over [`INPUT`]: its status, what it said and the filters it wrote.
fn masked(path: &impl Fn(&str) -> String, mask: &str) -> (i32, String, Vec<String>) {
    let (input, mask, out) = (path("in.vcf"), path(mask), path("out.vcf"));
    let _ = std::fs::remove_file(&out);
    let mut args = vec!["VariantFiltration", "-V", &input, "-O", &out];
    args.extend(["--mask", &mask, "--mask-name", "M"]);
    let (status, stderr) = run(&args);
    let filters = columns(&out).into_iter().map(|record| record[6].clone());
    (status, stderr, filters.collect())
}

#[test]
fn a_mask_is_read_in_every_format() {
    let path = scratch("mask-formats");
    let write = |name: &str, bytes: &[u8]| std::fs::write(path(name), bytes).expect("a mask");
    for format in ["vcf", "bed", "interval_list", "table", "gff3"] {
        let (name, text) = (format!("mask.{format}"), features(format));
        write(&name, text.as_bytes());
        index(&path(&name), &text);
    }
    write("upper.BED", features("bed").as_bytes());
    index(&path("upper.BED"), &features("bed"));
    for format in ["vcf", "bed"] {
        let name = format!("mask.{format}.gz");
        let level = gatk_engine::bgzf::HTSJDK_COMPRESSION_LEVEL;
        let bytes = gatk_engine::bgzf::compress(features(format).as_bytes(), level);
        write(&name, &bytes.expect("the BGZF stream"));
        assert_eq!(run(&["IndexFeatureFile", "-I", &path(&name)]).0, 0);
    }
    let (text, bcf) = (path("mask.vcf"), path("mask.bcf"));
    assert_eq!(run(&["SelectVariants", "-V", &text, "-O", &bcf]).0, 0);
    for name in [
        "mask.vcf",
        "mask.bed",
        "mask.interval_list",
        "mask.table",
        "mask.gff3",
        "upper.BED",
        "mask.vcf.gz",
        "mask.bed.gz",
        "mask.bcf",
    ] {
        let (status, stderr, filters) = masked(&path, name);
        assert_eq!(
            (status, &filters[..]),
            (0, &["PASS".to_string(), "M".to_string()][..]),
            "{name}: {stderr}"
        );
    }
}

/// Of each alternate the mask is asked as of a record that has no filter, whatever its record's are.
#[test]
fn a_mask_is_asked_for_each_allele_of_a_record_it_filtered_before() {
    let path = scratch("mask-alleles");
    let input = INPUT.replace("\tC\t50\t.\t", "\tC,G\t50\tM\t");
    std::fs::write(path("in.vcf"), input).expect("the input");
    std::fs::write(path("mask.bed"), features("bed")).expect("a mask");
    index(&path("mask.bed"), &features("bed"));
    let (input, mask, out) = (path("in.vcf"), path("mask.bed"), path("out.vcf"));
    for (more, expected) in [
        (&[][..], ["SITE|SITE", "M|M"]),
        (&["--filter-not-in-mask"], ["M|M", "SITE|SITE"]),
    ] {
        let mut args = vec!["VariantFiltration", "-V", &input, "-O", &out];
        args.extend(["--mask", &mask, "--mask-name", "M"]);
        args.extend(["--apply-allele-specific-filters"].iter().chain(more));
        let (status, stderr) = run(&args);
        assert_eq!(status, 0, "{more:?}: {stderr}");
        for (record, status) in columns(&out).iter().zip(expected) {
            let status = format!("AS_FilterStatus={status}");
            let mut fields = record[7].split(';');
            assert!(fields.any(|field| field == status), "{more:?}: {record:?}");
        }
        assert_eq!(columns(&out).len(), 2, "{more:?}");
    }
}

/// Nothing is masked by a file that cannot be read, and the run says so; a line past what the
/// queries read is nobody's business.
#[test]
fn a_mask_that_does_not_read_is_refused() {
    let path = scratch("mask-refusals");
    let write = |name: &str, bytes: &[u8]| std::fs::write(path(name), bytes).expect("a mask");
    write("none.bed", features("bed").as_bytes());
    write("mask.txt", features("bed").as_bytes());
    let level = gatk_engine::bgzf::HTSJDK_COMPRESSION_LEVEL;
    let bytes = gatk_engine::bgzf::compress(features("vcf").as_bytes(), level);
    let bytes = bytes.expect("the BGZF stream");
    write("cut.vcf.gz", &bytes);
    assert_eq!(run(&["IndexFeatureFile", "-I", &path("cut.vcf.gz")]).0, 0);
    write("cut.vcf.gz", &bytes[..bytes.len() / 2]);
    // Sound masks of another assembly, by the lengths in a header and by the names in an index.
    let other = features("vcf").replace("length=1000", "length=999");
    write("other.vcf", other.as_bytes());
    write("other.bed", features("bed").replace("chr1", "1").as_bytes());
    assert_eq!(run(&["IndexFeatureFile", "-I", &path("other.bed")]).0, 0);
    write("garbage.bed", features("bed").as_bytes());
    write("garbage.bed.idx", b"garbage");
    write("half.bed", features("bed").as_bytes());
    write("half.vcf.gz", &bytes);
    for (whole, half) in [
        ("other.bed.idx", "half.bed.idx"),
        ("cut.vcf.gz.tbi", "half.vcf.gz.tbi"),
    ] {
        let index = std::fs::read(path(whole)).expect("an index");
        write(half, &index[..index.len() / 2]);
    }
    write("none.pileup", b"chr1\t20\tA\t1\t.\tI\n");
    for (name, status, refusal) in [
        (
            "none.bed",
            2,
            "must support random access to enable queries by interval",
        ),
        ("mask.txt", 2, "no suitable codecs found"),
        (
            "cut.vcf.gz",
            3,
            "GATKException: Error initializing feature reader for path",
        ),
        (
            "other.vcf",
            2,
            "Input files best available and features have incompatible contigs: Found contigs with \
             the same name but different lengths",
        ),
        ("other.bed", 2, "incompatible contigs: No overlapping contigs found"),
        (
            "garbage.bed",
            3,
            "htsjdk.tribble.TribbleException: Problem detecting index type",
        ),
        (
            "half.bed",
            3,
            "htsjdk.tribble.TribbleException: Failed to create index from stream.",
        ),
        (
            "half.vcf.gz",
            3,
            "htsjdk.samtools.FileTruncatedException: Premature end of file: /",
        ),
        ("none.pileup", 2, "must support random access"),
    ] {
        let (ran, stderr, _) = masked(&path, name);
        assert_eq!(ran, status, "{name}: {stderr}");
        assert!(stderr.contains(refusal), "{name}: {stderr}");
    }
    // Under the sound file's index, one line spoilt: the one a query reads, then the last.
    for (format, sound, spoilt, status, refusal) in [
        (
            "vcf",
            "\t20\t.\tAC\tA",
            "\t20\t.\tAC\tQ",
            3,
            "htsjdk.tribble.TribbleException: The provided VCF file is malformed at approximately \
             line number 4: unparsable vcf record with allele Q, for input source: ",
        ),
        (
            "bed",
            "\t19\t21",
            "\t1x\t21",
            3,
            "MalformedFeatureFile: Error parsing LineIteratorImpl(SynchronousLineReader) at the \
             first queried after chr1:10, for input source: ",
        ),
        (
            "interval_list",
            "21\t+",
            "21\t.",
            3,
            "IllegalArgumentException: Invalid strand field: .",
        ),
        (
            "table",
            "1:20-21",
            "1:2x-21",
            2,
            "Problem parsing start/end value in interval string. Value was: 2x",
        ),
        (
            "gff3",
            "ID=g20",
            "ID g20",
            3,
            "htsjdk.tribble.TribbleException: Attribute string ID g20 is invalid, for input source: ",
        ),
    ] {
        let name = format!("mask.{format}");
        let text = features(format);
        index(&path(&name), &text);
        assert_eq!(text.matches(sound).count(), 1, "{format}");
        write(&name, text.replace(sound, spoilt).as_bytes());
        let (ran, stderr, _) = masked(&path, &name);
        assert_eq!(ran, status, "{name}: {stderr}");
        assert!(stderr.contains(refusal), "{name}: {stderr}");
        if format != "gff3" {
            write(
                &name,
                text.replace("900000", "9000x0")
                    .replace("899999", "89999x")
                    .as_bytes(),
            );
            let (ran, stderr, filters) = masked(&path, &name);
            assert_eq!(ran, 0, "{name}: {stderr}");
            assert_eq!(filters, ["PASS", "M"], "{name}");
        }
    }
}
