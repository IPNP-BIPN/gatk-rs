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

/// The FILTER names and the INFO keys of a BCF's first record, in the file's order.
fn ids_of_the_first_record(bcf: &[u8]) -> (Vec<String>, Vec<String>) {
    /// A typed value's bytes, and what follows them.
    fn typed(bytes: &[u8]) -> (&[u8], &[u8]) {
        let width = match bytes[0] & 15 {
            0 => 0,
            2 => 2,
            3 | 5 => 4,
            _ => 1,
        };
        bytes[1..].split_at((bytes[0] >> 4) as usize * width)
    }
    let length = u32::from_le_bytes(bcf[5..9].try_into().expect("four bytes")) as usize;
    let header = std::str::from_utf8(&bcf[9..9 + length]).expect("a header");
    let mut names = vec!["PASS"];
    for line in header.lines() {
        let id = ["##FILTER=<ID=", "##INFO=<ID=", "##FORMAT=<ID="]
            .iter()
            .find_map(|kind| line.strip_prefix(kind)?.split(',').next());
        names.extend(id.filter(|id| !names.contains(id)));
    }
    let named = |ids: &[u8]| -> Vec<String> {
        ids.iter()
            .map(|&id| names[id as usize].to_string())
            .collect()
    };
    // Two lengths, CHROM, POS, rlen and QUAL; then the counts, ID, REF and ALT.
    let site = &bcf[9 + length + 24..];
    let fields = u16::from_le_bytes([site[0], site[1]]);
    let mut rest = &site[8..];
    for _ in 0..3 {
        rest = typed(rest).1;
    }
    let (filters, mut rest) = typed(rest);
    let mut keys = Vec::new();
    for _ in 0..fields {
        let (key, value) = typed(rest);
        keys.extend(named(key));
        rest = typed(value).1;
    }
    (named(filters), keys)
}

/// `BCF2Writer` writes a record's filters and fields in the order of the set and the map the tool
/// left them in. GATK 4.7.0.0 wrote these two of this record.
#[test]
fn a_bcf_has_the_order_of_the_tools_maps() {
    let path = scratch("bcf-order");
    let field = |id: &str, number: &str, kind: &str| {
        format!("##INFO=<ID={id},Number={number},Type={kind},Description=\"d\">\n")
    };
    let vcf = [
        "##fileformat=VCFv4.2\n##FILTER=<ID=LowQ,Description=\"d\">\n",
        &field("AC", "A", "Integer"),
        &field("AF", "A", "Float"),
        &field("AN", "1", "Integer"),
        &field("DP", "1", "Integer"),
        &field("QD", "1", "Float"),
        &field("DB", "0", "Flag"),
        "##contig=<ID=c1,length=30000>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n",
        "c1\t598\t.\tC\tA\t30\tLowQ\tAC=1;AF=0.25;AN=4;DP=20;QD=0.00;DB\n",
    ];
    std::fs::write(path("in.vcf"), vcf.concat()).expect("the input");
    let reads = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:c1\tLN:30000\n@RG\tID:r\tSM:s\n";
    std::fs::write(path("in.sam"), reads).expect("the reads");
    let bcf = |args: &str| {
        let args = args.replace('@', &path(""));
        let (status, stderr) = run(&args.split(' ').collect::<Vec<_>>());
        assert_eq!(status, 0, "{stderr}");
        ids_of_the_first_record(&std::fs::read(path("out.bcf")).expect("the output"))
    };
    let (filters, keys) =
        bcf("VariantFiltration -V @in.vcf --filter-expression QD<20.0 --filter-name q -O @out.bcf");
    assert_eq!(filters, ["LowQ", "q"]);
    assert_eq!(keys, ["AC", "QD", "AF", "DP", "AN", "DB"]);

    let indexed = "PrintReads -I @in.sam -O @in.bam".replace('@', &path(""));
    let (status, stderr) = run(&indexed.split(' ').collect::<Vec<_>>());
    assert_eq!(status, 0, "{stderr}");
    let (filters, keys) = bcf("AnnotateVcfWithBamDepth -I @in.bam -V @in.vcf -O @out.bcf");
    assert_eq!(filters, ["LowQ"]);
    assert_eq!(keys, ["AC", "QD", "AF", "DP", "AN", "DB", "BAM_DEPTH"]);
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
            std::fs::write(&bad, genotyped(samples, position, "0/1")).expect("an input");
            assert_eq!(run(&["IndexFeatureFile", "-I", &bad]).0, 0);
            std::fs::write(&bad, genotyped(samples, position, "0/7")).expect("an input");
            let (indexed, stderr) = run(&["IndexFeatureFile", "-I", &bad, "-O", &path("x.idx")]);
            assert_eq!(indexed, if status == 3 { 2 } else { 0 }, "{stderr}");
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
        "pileup" => ("", |at| format!("chr1\t{at}\tA\t1\t.\tI\n")),
        "counts.tsv" => (
            "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:1000000\n@RG\tID:GATKCopyNumber\tSM:a\n\
             CONTIG\tSTART\tEND\tCOUNT\n",
            |at| format!("chr1\t{at}\t{}\t3\n", at + 1),
        ),
        "rd.txt" => ("#Chr\tStart\tEnd\ta\n", |at| {
            format!("chr1\t{}\t{}\t3\n", at - 1, at + 1)
        }),
        "baf.txt" => ("", |at| format!("chr1\t{}\t0.5\ta\n", at - 1)),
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
    for format in [
        "vcf",
        "bed",
        "interval_list",
        "table",
        "gff3",
        "pileup",
        "counts.tsv",
        "rd.txt",
        "baf.txt",
    ] {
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
        "mask.pileup",
        "mask.counts.tsv",
        "mask.rd.txt",
        "mask.baf.txt",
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
    let compressed = |text: String| {
        gatk_engine::bgzf::compress(text.as_bytes(), level).expect("the BGZF stream")
    };
    let bytes = compressed(features("vcf"));
    let unplaced = features("vcf").replace("chr1\t20\t", "chr1\t2x\t");
    write("number.vcf.gz", &compressed(unplaced));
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
    let sound = std::fs::read(path("cut.vcf.gz.tbi")).expect("an index");
    write("number.vcf.gz.tbi", &sound);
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
        (
            "number.vcf.gz",
            3,
            "java.lang.NumberFormatException: For input string: \"2x\"",
        ),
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

/// A record of chr1 and two of chr2, with what the tools that ask a track beside them need.
const SCORED: &str = "##fileformat=VCFv4.2\n\
##INFO=<ID=QD,Number=1,Type=Float,Description=\"q\">\n\
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"g\">\n\
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"q\">\n\
##FORMAT=<ID=PL,Number=G,Type=Integer,Description=\"l\">\n\
##contig=<ID=chr1,length=1000>\n\
##contig=<ID=chr2,length=1000>\n\
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ta\n\
chr1\t10\t.\tA\tC\t50\t.\tQD=3.0\tGT:PL\t0/1:30,0,30\n\
chr2\t10\t.\tA\tC\t50\t.\tQD=3.0\tGT:PL\t0/1:30,0,30\n\
chr2\t20\t.\tAC\tA\t50\t.\tQD=3.0\tGT:PL\t0/1:30,0,30\n";

/// A track beside the driving file is asked through its index where the driving records are, and
/// refused for what the codec refuses there alone.
#[test]
fn a_side_file_is_read_where_the_queries_go() {
    let path = scratch("side-files");
    let (input, side, out) = (path("in.vcf"), path("side.vcf"), path("out.vcf"));
    let (header, _) = SCORED.split_once("chr1\t10").expect("a record");
    let (_, driving) = SCORED.split_once("0,30\n").expect("a record");
    std::fs::write(&input, header.to_string() + driving).expect("the input");
    let output = ["-O", &out[..]];
    let tranches = "--info-key QD --snp-tranche 50 --indel-tranche 50";
    let tranches: Vec<&str> = output.into_iter().chain(tranches.split(' ')).collect();
    let tools = [
        ("SelectVariants", &output[..], "--concordance"),
        ("SelectVariants", &output, "--discordance"),
        ("VariantAnnotator", &output, "--dbsnp"),
        ("VariantAnnotator", &output, "--comp:x"),
        ("ValidateVariants", &[], "--dbsnp"),
        (
            "CalculateGenotypePosteriors",
            &output,
            "--supporting-callsets",
        ),
        ("FilterVariantTranches", &tranches, "--resource"),
    ];
    let ask = |(tool, more, track): (&str, &[&str], &str)| {
        run(&[&[tool, "-V", &input][..], more, &[track, &side]].concat())
    };
    let refused = "unparsable vcf record with allele Q, for input source: ";
    for (sound, spoilt, status, refusal) in [
        ("", "", 0, ""),
        // On a contig before the first driving record's, then under one.
        ("chr1\t10\t.\tA\tC", "chr1\t10\t.\tA\tQ", 0, ""),
        ("chr2\t20\t.\tAC\tA", "chr2\t20\t.\tAC\tQ", 3, refused),
    ] {
        std::fs::write(&side, SCORED).expect("a track");
        assert_eq!(run(&["IndexFeatureFile", "-I", &side]).0, 0);
        std::fs::write(&side, SCORED.replace(sound, spoilt)).expect("a track");
        for tool in tools {
            let (ran, stderr) = ask(tool);
            assert_eq!(ran, status, "{tool:?} {spoilt}: {stderr}");
            assert!(stderr.contains(refusal), "{tool:?} {spoilt}: {stderr}");
        }
    }
    std::fs::write(&side, SCORED).expect("a track");
    std::fs::remove_file(path("side.vcf.idx")).expect("its index");
    for tool in tools {
        let (ran, stderr) = ask(tool);
        assert_eq!(ran, 2, "{tool:?} without an index: {stderr}");
        let refusal = "must support random access to enable queries by interval";
        assert!(stderr.contains(refusal), "{tool:?}: {stderr}");
    }
}

/// A Java `int` holds neither a mask's window nor what a query reads past it beyond 2^31 - 1.
#[test]
fn a_mask_extension_past_an_int_is_refused() {
    let path = scratch("mask-extension");
    std::fs::write(path("mask.bed"), features("bed")).expect("a mask");
    index(&path("mask.bed"), &features("bed"));
    let (input, mask, out) = (path("in.vcf"), path("mask.bed"), path("out.vcf"));
    for (extension, status) in [("2147383000", 0), ("2147383640", 3), ("2147483640", 3)] {
        let mut args = vec!["VariantFiltration", "-V", &input, "-O", &out];
        args.extend(["--mask", &mask, "--mask-extension", extension]);
        let (ran, stderr) = run(&args);
        assert_eq!(ran, status, "{extension}: {stderr}");
        let refusal = "java.lang.ArithmeticException: integer overflow";
        assert_eq!(
            stderr.contains(refusal),
            status == 3,
            "{extension}: {stderr}"
        );
        if status == 0 {
            let filters: Vec<String> = (columns(&out).iter()).map(|line| line[6].clone()).collect();
            assert_eq!(filters, ["Mask", "Mask"]);
        }
    }
}

/// The name of an output says its format, whatever the case of a compressed one's; one that says
/// none is that of the file it leads to, or VCF to GATK's own tools.
#[test]
fn the_name_of_an_output_says_its_format() {
    let path = scratch("output-names");
    let input = path("in.vcf");
    let (compressed, bcf, text) = (&b"\x1f\x8b"[..], &b"BCF"[..], &b"##f"[..]);
    for tool in [
        &["SelectVariants", "-V"][..],
        &["VariantFiltration", "-V"],
        &["VariantAnnotator", "-V"],
        &["SortVcf", "-I"],
    ] {
        for (name, target, format, index) in [
            ("a.vcf.gz", None, compressed, "tbi"),
            ("a.vcf.bgzf", None, compressed, "tbi"),
            ("a.vcf.gzip", None, compressed, "tbi"),
            ("a.vcf.BGZ", None, compressed, "tbi"),
            ("a.VCF.GZ", None, compressed, "tbi"),
            ("a.bcf", None, bcf, "idx"),
            ("to_gz", Some("target.vcf.gz"), compressed, "tbi"),
            ("to_bcf", Some("target.bcf"), bcf, "idx"),
            ("to_vcf", Some("target.vcf"), text, "idx"),
            ("a.VCF", None, text, "idx"),
            ("a.txt", None, text, "idx"),
        ] {
            let output = path(&format!("{}.{name}", tool[0]));
            if let Some(target) = target {
                let target = path(&format!("{}.{target}", tool[0]));
                std::fs::write(&target, "old").expect("a file");
                std::os::unix::fs::symlink(&target, &output).expect("a link");
            }
            let (status, stderr) = run(&[tool, &[&input, "-O", &output]].concat());
            if tool[0] == "SortVcf" && ["a.VCF", "a.txt"].contains(&name) {
                assert_eq!(status, 3, "{name}: {stderr}");
                let refusal = "java.lang.IllegalArgumentException: Output format type is not set";
                assert!(stderr.contains(refusal), "{name}: {stderr}");
                continue;
            }
            assert_eq!(status, 0, "{tool:?} {name}: {stderr}");
            let written = std::fs::read(&output).expect("the output");
            assert!(written.starts_with(format), "{tool:?} {name}");
            assert!(
                std::fs::metadata(format!("{output}.{index}")).is_ok(),
                "{tool:?} {name}: no index"
            );
            // GATK reads one through its index where its own name says it is compressed.
            if format == compressed && target.is_none() {
                let again = run(&["IndexFeatureFile", "-I", &output]);
                assert_eq!(again.0, 0, "{name}: {}", again.1);
                let args = ["CountVariants", "-V", &output, "-L", "chr1:15-30"];
                assert_eq!(run(&args).0, 0, "{name}");
            }
        }
    }
    let (first, second) = (path("SelectVariants.a.vcf.gz"), path("gathered.bcf"));
    let (status, stderr) = run(&["GatherVcfsCloud", "-I", &first, "-O", &second]);
    assert_eq!(status, 0, "{stderr}");
    let gathered = std::fs::read(&second).expect("the output");
    assert!(gathered.starts_with(b"BCF"), "a block copy");
}

/// `VariantContextWriterBuilder.build` says one thing of a VCF it cannot open and the index's writer
/// one of an index it cannot close; the table's and the FASTA's writers make a user error of theirs.
#[test]
fn an_output_that_cannot_be_opened_is_refused_in_gatks_words() {
    let path = scratch("no-output");
    let input = path("in.vcf");
    let missing = path("missing/o.vcf");
    let closed = path("closed.vcf");
    std::fs::create_dir(format!("{closed}.idx")).expect("a directory");
    let class = "htsjdk.samtools.util.RuntimeIOException: ";
    for tool in [
        &["SelectVariants", "-V"][..],
        &["VariantFiltration", "-V"],
        &["SortVcf", "-I"],
    ] {
        for (output, refusal) in [
            (&missing, format!("{class}File not found: {missing}\n")),
            (
                &closed,
                format!("{class}Unable to close index for file://{closed}\n"),
            ),
        ] {
            let (status, stderr) = run(&[tool, &[&input, "-O", output]].concat());
            assert_eq!(status, 3, "{tool:?}: {stderr}");
            assert!(stderr.contains(&refusal), "{tool:?}: {stderr}");
        }
    }
    let compressed = path("closed.vcf.gz");
    std::fs::create_dir(format!("{compressed}.tbi")).expect("a directory");
    let (status, stderr) = run(&["SelectVariants", "-V", &input, "-O", &compressed]);
    assert_eq!(status, 3, "{stderr}");
    let refusal = format!("{class}Unable to close index for file://{compressed}\n");
    assert!(stderr.contains(&refusal), "{stderr}");
    let table = path("table.tsv");
    std::os::unix::fs::symlink(path("missing/t.tsv"), &table).expect("a link");
    let (status, stderr) = run(&["VariantsToTable", "-V", &input, "-F", "POS", "-O", &table]);
    assert_eq!(status, 2, "{stderr}");
    assert!(stderr.contains(&table), "{stderr}");

    let reference = path("r.fasta");
    std::fs::write(&reference, format!(">chr1\n{}\n", "A".repeat(1000))).expect("a reference");
    std::fs::write(path("r.fasta.fai"), "chr1\t1000\t6\t1000\t1001\n").expect("its index");
    std::fs::write(path("r.dict"), "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:1000\n").expect("its dictionary");
    let copy = path("missing/o.fasta");
    let (status, stderr) = run(&["FastaReferenceMaker", "-R", &reference, "-O", &copy]);
    assert_eq!(status, 2, "{stderr}");
    let refusal = format!("Couldn't create {copy}, encountered exception: {copy}\n");
    assert!(stderr.contains(&refusal), "{stderr}");
}
