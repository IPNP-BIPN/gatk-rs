//! Tables and annotations whose numbers, rows or columns their reader refuses, through one tool of
//! each reader. The messages and the exit codes are GATK 4.7.0.0's by its source.

use std::io::Write;

const SAM: &str = "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:1000\n@RG\tID:GATKCopyNumber\tSM:s\n";
const STATS: &str = "statistic\tvalue\n";
const SEGMENTS: &str = "CONTIG\tSTART\tEND\tNUM_POINTS_COPY_RATIO\tMEAN_LOG2_COPY_RATIO\n";
const COUNTS: &str = "CONTIG\tSTART\tEND\tCOUNT\n";
const DEPTH: &str = "#Chr\tStart\tEnd\ts\n";

/// The exit code and the standard error of the command line `line`, whose words have no space.
fn run(line: &str) -> (i32, String) {
    let args: Vec<String> = line.split(' ').map(str::to_string).collect();
    let outcome = gatk_cli::run(&args);
    (outcome.status, outcome.stderr)
}

#[test]
fn a_malformed_table_is_refused_by_its_reader() {
    let dir =
        std::env::temp_dir().join(format!("gatk-cli-malformed-tables-{}", std::process::id()));
    std::fs::create_dir_all(&dir).expect("a scratch directory");
    let at = |name: &str| dir.join(name).display().to_string();
    let write = |name: &str, bytes: &[u8]| std::fs::write(at(name), bytes).expect("an input");
    write(
        "ref.fasta",
        format!(">chr1\n{}\n", "ACGT".repeat(15)).as_bytes(),
    );
    write("ref.fasta.fai", b"chr1\t60\t6\t60\t61\n");
    write("ref.dict", b"@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:60\n");
    write("counts.dict", b"@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:1000\n");

    let (out, reference, dictionary) = (at("out"), at("ref.fasta"), at("counts.dict"));
    let stats = format!("MergeMutectStats --stats @IN -O {out}");
    let call = format!("CallCopyRatioSegments -I @IN -O {out}");
    let filter = format!(
        "FilterIntervals -I @IN -L chr1:1-100 --interval-merging-rule OVERLAPPING_ONLY -O {out}"
    );
    let print =
        format!("PrintReadCounts -F @IN --output-prefix {out} --sequence-dictionary {dictionary}");
    let condense =
        format!("CondenseDepthEvidence -F @IN -O {out}.rd.txt --sequence-dictionary {dictionary}");
    let contamination = format!("CalculateContamination -I @IN -O {out}");
    let merge = format!("MergeAnnotatedRegions --segments @IN -R {reference} -O {out}");

    let table = |line: usize, what: &str| {
        format!("Bad input: format error in '@IN' at line {line}: {what}")
    };
    let int = |line, column: &str, value: &str| {
        let what = format!("expected int value for column {column} but found {value}");
        table(line, &what)
    };
    let short = |line, values, columns| {
        let what = format!(
            "mismatch between number of values in line ({values}) and number of columns ({columns})"
        );
        table(line, &what)
    };
    let feature = "htsjdk.tribble.TribbleException$MalformedFeatureFile: Error parsing \
                   LineIteratorImpl(SynchronousLineReader) at the first record, for input source: @IN";
    let cases = [
        (
            &stats,
            "a.stats",
            format!("{STATS}callable\t1x\n"),
            2,
            int(2, "value", "1x"),
        ),
        (
            &stats,
            "b.stats",
            format!("{STATS}callable\n"),
            2,
            short(2, 1, 2),
        ),
        (
            &stats,
            "c.stats",
            "statistic\tcount\ncallable\t1\n".to_string(),
            3,
            "java.lang.IllegalArgumentException: there is no such column: value".to_string(),
        ),
        (
            &stats,
            "d.stats",
            format!("{STATS}{STATS}callable\t1\n"),
            0,
            String::new(),
        ),
        (
            &call,
            "a.seg",
            format!("{SAM}{SEGMENTS}chr1\t1x\t9\t3\t0.5\n"),
            2,
            int(5, "START", "1x"),
        ),
        (
            &call,
            "b.seg",
            format!("{SAM}{SEGMENTS}chr1\t1\t9\t3\t0,5\n"),
            2,
            int(5, "MEAN_LOG2_COPY_RATIO", "0,5"),
        ),
        (
            &filter,
            "a.counts.tsv",
            format!("{SAM}{COUNTS}chr1\t1\t9\t3.0\n"),
            2,
            int(5, "COUNT", "3.0"),
        ),
        (
            &filter,
            "b.counts.tsv",
            format!("{SAM}{COUNTS}chr1\t1\t9\n"),
            2,
            short(5, 3, 4),
        ),
        (
            &print,
            "c.counts.tsv",
            format!("{SAM}{COUNTS}chr1\t1\t9\t3.0\n"),
            2,
            "Unknown file is malformed: Line = chr1\t1\t9\t3.0 is not formatted correctly."
                .to_string(),
        ),
        (
            &print,
            "d.counts.tsv",
            format!("{SAM}{COUNTS}chr1\t1\t9\t-3\n"),
            3,
            "java.lang.IllegalArgumentException: Can't construct SimpleCount with negative count \
             at chr1:1-9."
                .to_string(),
        ),
        (
            &contamination,
            "a.pileups",
            "contig\tposition\tref_count\talt_count\tother_alt_count\tallele_frequency\n\
             chr1\t10\t20\t18\t0\t0.1\n"
                .to_string(),
            3,
            "java.lang.IllegalStateException: some data line value remains undefined: e.g. column \
             'sample' index 0"
                .to_string(),
        ),
        (
            &print,
            "a.rd.txt",
            format!("{DEPTH}chr1\t0\t9\tx\n"),
            3,
            feature.to_string(),
        ),
        (
            &condense,
            "b.rd.txt",
            format!("{DEPTH}chr1\t0\t9x\t3\n"),
            3,
            feature.to_string(),
        ),
        (
            &condense,
            "c.rd.txt",
            format!("{DEPTH}chr1\t0\n"),
            3,
            "java.lang.IllegalArgumentException: Expected at least 3 columns but found 2"
                .to_string(),
        ),
        (
            &merge,
            "c.seg",
            "CONTIG\tSTART\tEND\tname\nchr1\t1x\t9\ta\n".to_string(),
            2,
            "Unknown file is malformed: Could not convert value (For input string: \"1x\") from \
             input file into a number for Data Source: "
                .to_string(),
        ),
    ];
    for (command, name, text, code, refusal) in &cases {
        write(name, text.as_bytes());
        let input = at(name);
        let (status, stderr) = run(&command.replace("@IN", &input));
        assert_eq!(status, *code, "{name}: {stderr}");
        assert!(
            stderr.contains(&refusal.replace("@IN", &input)),
            "{name}: {stderr}"
        );
    }

    // `makeReaderMaybeGzipped`: by the name.
    let mut writer = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::default());
    writer
        .write_all(format!("{STATS}callable\t1\n").as_bytes())
        .expect("a gzipped table");
    write("e.stats.gz", &writer.finish().expect("a gzipped table"));
    let read = |name: &str| {
        let (status, stderr) = run(&stats.replace("@IN", &at(name)));
        assert_eq!(status, 0, "{name}: {stderr}");
        std::fs::read_to_string(&out).expect("the merged table")
    };
    assert_eq!(read("e.stats.gz"), read("d.stats"));
    std::fs::remove_dir_all(&dir).ok();
}

/// The codec of a GTF is one for the three tools, which refuse what it refuses, and only where they
/// read it.
#[test]
fn a_malformed_gtf_is_refused_where_it_is_read() {
    let dir = std::env::temp_dir().join(format!("gatk-cli-malformed-gtf-{}", std::process::id()));
    std::fs::create_dir_all(&dir).expect("a scratch directory");
    let at = |name: &str| dir.join(name).display().to_string();
    let write = |name: &str, text: &str| std::fs::write(at(name), text).expect("an input");
    let gene = |contig: &str| {
        let line = |kind: &str| {
            format!(
                "{contig}\tena\t{kind}\t10\t90\t.\t+\t.\tgene_id {contig}; transcript_id t{contig}; \
                 gene_type c; gene_name {contig};\n"
            )
        };
        ["gene", "transcript", "exon"].map(line).concat()
    };
    let good = gene("chr1") + &gene("chr2");
    write("genes.gtf", &good);
    let contigs = "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:1000\n@SQ\tSN:chr2\tLN:1000\n";
    write("genes.dict", contigs);
    write(
        "sv.vcf",
        // A deletion's SVLEN is never asked for.
        "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=1000>\n\
         ##INFO=<ID=END,Number=1,Type=Integer,Description=\"e\">\n\
         ##INFO=<ID=SVLEN,Number=1,Type=Integer,Description=\"l\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
         chr1\t20\td\tN\t<DEL>\t.\t.\tEND=30;SVLEN=.\n",
    );
    let gtf = at("genes.gtf");
    let index = format!("IndexFeatureFile -I {gtf}");
    let bed = format!(
        "GtfToBed --gtf-path {gtf} --sequence-dictionary {} --output {}",
        at("genes.dict"),
        at("out.bed")
    );
    let annotate = format!(
        "SVAnnotate -V {} --protein-coding-gtf {gtf} -O {}",
        at("sv.vcf"),
        at("out.vcf")
    );
    for line in [&index, &bed, &annotate] {
        let (status, stderr) = run(line);
        assert_eq!(status, 0, "{line}: {stderr}");
    }

    // `createVCFWriter(null)`, after the GTF and before the first record (fuzzer, CI run 51471346784).
    write(
        "bad.vcf",
        "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=1000>\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nchr1\tx\n",
    );
    let nowhere = |vcf: &str| format!("SVAnnotate -V {} --protein-coding-gtf {gtf}", at(vcf));
    for vcf in ["sv.vcf", "bad.vcf"] {
        let (status, stderr) = run(&nowhere(vcf));
        assert_eq!(status, 3, "{vcf}: {stderr}");
        assert!(
            stderr.contains("Null object is not allowed here."),
            "{stderr}"
        );
    }

    // The last line is an exon of chr2.
    let end = good.rfind("90").expect("the end of the last line");
    write(
        "genes.gtf",
        &(good[..end].to_string() + "9o" + &good[end + 2..]),
    );
    for line in [
        &index,
        &bed,
        &annotate,
        &nowhere("sv.vcf"),
        &format!("{bed} -L chr2"),
    ] {
        let (status, stderr) = run(line);
        assert_eq!(status, 2, "{line}: {stderr}");
        let refusal =
            "Unknown file is malformed: Cannot read integer value for start/end position!";
        assert!(stderr.contains(refusal), "{line}: {stderr}");
    }
    let (status, stderr) = run(&format!("{bed} -L chr1"));
    assert_eq!(status, 0, "{stderr}");
    let rows = std::fs::read_to_string(at("out.bed")).expect("the rows");
    assert_eq!(rows, "chr1\t10\t90\tchr1\n");
    std::fs::remove_dir_all(&dir).ok();
}
