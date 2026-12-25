//! `BaseRecalibrator --known-sites sites.vcf.gz`, end to end (#1453).
//!
//! Every best-practices BQSR command line hands the tool its known sites bgzipped (dbSNP, Mills),
//! and the port read each file as UTF-8 text, refusing a `.vcf.gz` as `Cannot read non-existent
//! file`. This suite writes one small run's inputs, bgzips the known sites into several BGZF
//! blocks and indexes them, and checks that:
//!
//!  * **the bgzipped file gives the table the plain one gives**, which is the table the oracle
//!    corpus checks for the plain VCF;
//!  * **the sites are actually read**: no sites at all gives another table;
//!  * **a bgzipped file with no `.tbi` is refused in GATK's words**, as GATK refuses it, and so is a
//!    file with no index by `BaseRecalibratorSpark`, whose task it stops;
//!  * **a line the codec refuses ends the run where a query reads it, and nowhere else**, as in
//!    the other tools that ask a track by query (Pileup, VariantEval);
//!  * **and of a file edited after it was indexed, a run has what the index finds**, in the tools
//!    that read a track or their own variants a long stretch at a time too.

use gatk_tools::main_entry::{self, Failure};

const LENGTH: usize = 3000;

fn scratch(name: &str) -> std::path::PathBuf {
    let dir = std::env::temp_dir().join(name);
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).expect("a scratch directory");
    dir
}

/// A fixed pseudo-random reference of one contig, with its index and dictionary.
fn bases() -> Vec<u8> {
    let mut state: u32 = 12345;
    (0..LENGTH)
        .map(|_| {
            state = state.wrapping_mul(1_103_515_245).wrapping_add(12345);
            b"ACGT"[(state >> 16) as usize % 4]
        })
        .collect()
}

fn write_reference(dir: &std::path::Path, bases: &[u8]) -> String {
    let mut fasta = String::from(">chr1\n");
    let offset = fasta.len();
    for line in bases.chunks(60) {
        fasta.push_str(std::str::from_utf8(line).expect("ASCII"));
        fasta.push('\n');
    }
    std::fs::write(dir.join("reference.fasta"), fasta).expect("the reference");
    std::fs::write(
        dir.join("reference.fasta.fai"),
        format!("chr1\t{LENGTH}\t{offset}\t60\t61\n"),
    )
    .expect("the index");
    std::fs::write(
        dir.join("reference.dict"),
        format!("@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:{LENGTH}\n"),
    )
    .expect("the dictionary");
    dir.join("reference.fasta").to_string_lossy().to_string()
}

/// Reads of fifty bases every forty, each with a mismatch at every twentieth reference position
/// it covers, so that the known sites at some of those positions change the table.
fn write_bam(dir: &std::path::Path, bases: &[u8]) -> String {
    use htsjdk_bam::cigar::{Cigar, CigarElement, Op};
    use htsjdk_bam::header::{ReadGroup, SamHeader, SequenceRecord};
    use htsjdk_bam::record::BamRecord;
    use htsjdk_bam::tag::{Tag, TagValue, Tags};
    use htsjdk_bam::writer::BamWriter;

    let mut header = SamHeader::default();
    header
        .sequences
        .push(SequenceRecord::new("chr1", LENGTH as i32));
    let mut group = ReadGroup::new("rg1");
    for (key, value) in [("SM", "sample1"), ("LB", "lib1"), ("PL", "ILLUMINA")] {
        group.attributes.set(key, value);
    }
    header.read_groups.push(group);

    let mut writer = BamWriter::new(Vec::new(), &header)
        .expect("the header")
        .with_index();
    for (index, start) in (0..LENGTH - 60).step_by(40).enumerate() {
        let mut read_bases = bases[start..start + 50].to_vec();
        for (offset, base) in read_bases.iter_mut().enumerate() {
            if (start + offset) % 20 == 0 {
                *base = if *base == b'A' { b'C' } else { b'A' };
            }
        }
        let mut tags = Tags::new();
        tags.insert(Tag::new(b"RG"), TagValue::Str("rg1".to_string()));
        let record = BamRecord {
            tags,
            read_name: format!("read{index}"),
            flags: if index % 2 == 0 { 0 } else { 0x10 },
            reference_index: 0,
            alignment_start: start as i32,
            mapping_quality: 60,
            cigar: Cigar::new(vec![CigarElement {
                op: Op::M,
                length: 50,
            }]),
            read_bases,
            base_qualities: (0..50).map(|offset| 20 + (offset % 15) as u8).collect(),
            ..BamRecord::default()
        };
        writer.write(&record).expect("the record");
    }
    let (bam, bai) = writer.finish_with_index().expect("the BAM");
    std::fs::write(dir.join("reads.bam"), bam).expect("the BAM");
    std::fs::write(dir.join("reads.bam.bai"), bai).expect("the index");
    dir.join("reads.bam").to_string_lossy().to_string()
}

/// A sites-only VCF: every other mismatch position on chr1, then enough sites on a contig no read
/// is on that the bgzipped file spans several BGZF blocks.
fn sites_vcf(with_sites: bool) -> String {
    let mut text = String::from(
        "##fileformat=VCFv4.2\n\
         ##contig=<ID=chr1,length=3000>\n\
         ##contig=<ID=chrZ,length=100000000>\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n",
    );
    if with_sites {
        let bases = bases();
        for position in (40..LENGTH - 60).step_by(40) {
            let base = bases[position] as char;
            let alt = if base == 'G' { 'T' } else { 'G' };
            text.push_str(&format!(
                "chr1\t{}\t.\t{base}\t{alt}\t.\t.\t.\n",
                position + 1
            ));
        }
        for position in 0..8000 {
            text.push_str(&format!(
                "chrZ\t{}\trs{position}\tA\tG\t.\tPASS\t.\n",
                position * 7 + 1
            ));
        }
    }
    text
}

fn bgzip(text: &str) -> Vec<u8> {
    gatk_engine::bgzf::compress(text.as_bytes(), gatk_engine::bgzf::HTSJDK_COMPRESSION_LEVEL)
        .expect("the BGZF stream")
}

/// The run's exit status, and its table, or what it printed when it failed.
fn recalibrate(dir: &std::path::Path, name: &str, sites: &str) -> (i32, String) {
    run(dir, "BaseRecalibrator", name, sites)
}

fn run(dir: &std::path::Path, tool: &str, name: &str, sites: &str) -> (i32, String) {
    let output = dir.join(format!("{name}.table"));
    let argv: Vec<String> = [
        tool,
        "-R",
        &dir.join("reference.fasta").to_string_lossy(),
        "-I",
        &dir.join("reads.bam").to_string_lossy(),
        "--known-sites",
        sites,
        "-O",
        &output.to_string_lossy(),
    ]
    .iter()
    .map(|argument| argument.to_string())
    .collect();
    let run = gatk_cli::run(&argv);
    let table = std::fs::read_to_string(&output).unwrap_or_default();
    (run.status, if run.status == 0 { table } else { run.stderr })
}

#[test]
fn a_bgzipped_known_sites_file_gives_the_plain_files_table() {
    let dir = scratch("gatk-cli-base-recalibrator-known-sites-gz");
    let bases = bases();
    write_reference(&dir, &bases);
    write_bam(&dir, &bases);

    let plain = dir.join("sites.vcf");
    std::fs::write(&plain, sites_vcf(true)).expect("the sites");
    let gz = dir.join("sites.vcf.gz");
    let compressed = bgzip(&sites_vcf(true));
    std::fs::write(&gz, &compressed).expect("the bgzipped sites");
    let empty = dir.join("none.vcf");
    std::fs::write(&empty, sites_vcf(false)).expect("no sites");
    // Known sites are queried, a plain file's too.
    for file in [&plain, &gz, &empty] {
        let index = gatk_cli::run(&[
            "IndexFeatureFile".to_string(),
            "-I".to_string(),
            file.to_string_lossy().to_string(),
        ]);
        assert_eq!(index.status, 0, "{}", index.stderr);
    }
    assert!(dir.join("sites.vcf.gz.tbi").exists());

    let (status, from_plain) = recalibrate(&dir, "plain", &plain.to_string_lossy());
    assert_eq!(status, 0, "{from_plain}");
    let (status, from_gz) = recalibrate(&dir, "gz", &gz.to_string_lossy());
    assert_eq!(status, 0, "{from_gz}");
    assert!(from_plain.starts_with("#:GATKReport"), "{from_plain}");
    assert_eq!(from_gz, from_plain);

    // The sites are read, not merely accepted: with none the same reads count other errors.
    let (status, from_none) = recalibrate(&dir, "none", &empty.to_string_lossy());
    assert_eq!(status, 0, "{from_none}");
    assert_ne!(from_none, from_plain);

    // A bgzipped file with no index is GATK's refusal, a user error.
    let unindexed = dir.join("unindexed.vcf.gz");
    std::fs::write(&unindexed, &compressed).expect("the unindexed sites");
    let (status, message) = recalibrate(&dir, "unindexed", &unindexed.to_string_lossy());
    assert_eq!(status, main_entry::exit_status(Failure::User));
    assert!(
        message.contains("An index is required but was not found for file"),
        "{message}"
    );

    let bare = dir.join("bare.vcf");
    std::fs::write(&bare, sites_vcf(true)).expect("the unindexed sites");
    let spark = "BaseRecalibratorSpark";
    let (status, message) = run(&dir, spark, "bare", &bare.to_string_lossy());
    assert_eq!(status, main_entry::exit_status(Failure::Other));
    let refusal = "failed 1 times: org.broadinstitute.hellbender.exceptions.UserException: Input ";
    assert!(message.contains(refusal), "{message}");

    // A line of a BED that `BEDCodec` refuses ends the run and is not one site less.
    let bed = dir.join("sites.bed").to_string_lossy().to_string();
    std::fs::write(&bed, "chr1\t40\t41\nchr1\t80\t81\n").expect("the BED");
    let index = ["IndexFeatureFile", "-I", &bed].map(str::to_string);
    assert_eq!(gatk_cli::run(&index).status, 0);
    let (status, from_bed) = recalibrate(&dir, "bed", &bed);
    assert_eq!(status, 0, "{from_bed}");
    std::fs::write(&bed, "chr1\t40\t41\nchr1\t8x\t81\n").expect("the spoilt BED");
    let (status, message) = recalibrate(&dir, "spoilt", &bed);
    assert_eq!(status, 3, "{message}");
    let refusal = "htsjdk.tribble.TribbleException$MalformedFeatureFile: Error parsing";
    assert!(message.contains(refusal), "{message}");
}

/// GATK asks these tracks for what overlaps each read, locus or record, through the index: a line
/// none of the queries reads is never decoded, and one that a query reads is refused there.
#[test]
fn a_malformed_line_is_refused_where_a_query_reads_it() {
    let dir = scratch("gatk-cli-tracks-by-query");
    let bases = bases();
    write_reference(&dir, &bases);
    write_bam(&dir, &bases);
    let path = |name: &str| dir.join(name).to_string_lossy().to_string();
    let evals: String = (sites_vcf(true).split_inclusive('\n'))
        .filter(|line| !line.starts_with("chrZ\t"))
        .collect();
    std::fs::write(path("evals.vcf"), evals).expect("the evals");

    let bed = "chr1\t40\t41\nchr1\t80\t81\nchrZ\t80\t81\n";
    let vcf = "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=3000>\n\
               ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"g\">\n\
               #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ta\n\
               chr1\t81\t.\tA\tG\t50\t.\t.\tGT\t0/1\n\
               chrZ\t81\t.\tA\tG\t50\t.\t.\tGT\t0/1\n";
    // The track, a line no query reads spoilt, and one that a query reads. No tool looks at the
    // genotypes of a track, so a spoilt one is nothing to it.
    let bed = (
        "track.bed",
        bed,
        vec![("chrZ\t80", "chrZ\t8x")],
        ("chr1\t80", "chr1\t8x"),
    );
    let vcf = (
        "track.vcf",
        vcf,
        vec![("chrZ\t81\t.\tA\tG\t50", "chrZ\t81\t.\tA\tG\t5x")],
        ("chr1\t81\t.\tA\tG\t50", "chr1\t81\t.\tA\tG\t5x"),
    );
    let recalibrator = "BaseRecalibrator -R {R} -I {I} -O {O} --known-sites {T}";
    let pileup = "Pileup -R {R} -I {I} -O {O} --metadata {T}";
    let eval = "VariantEval -R {R} --eval {E} -O {O} -no-ev -no-st -EV CountVariants \
                -ST IntervalStratification --strat-intervals {T}";
    for (tool, (name, text, unread, read)) in [
        (recalibrator, &bed),
        (recalibrator, &vcf),
        (pileup, &vcf),
        (eval, &bed),
        (eval, &vcf),
    ] {
        let track = path(name);
        let run = |text: &str| -> (i32, String) {
            std::fs::write(&track, text).expect("the track");
            let output = path("out");
            let argv: Vec<String> = (tool.split_whitespace())
                .map(|word| match word {
                    "{R}" => path("reference.fasta"),
                    "{I}" => path("reads.bam"),
                    "{E}" => path("evals.vcf"),
                    "{O}" => output.clone(),
                    "{T}" => track.clone(),
                    word => word.to_string(),
                })
                .collect();
            let run = gatk_cli::run(&argv);
            let written = std::fs::read_to_string(&output).unwrap_or_default();
            (
                run.status,
                if run.status == 0 { written } else { run.stderr },
            )
        };
        std::fs::write(&track, text).expect("the track");
        let index = ["IndexFeatureFile", "-I", &track].map(str::to_string);
        assert_eq!(gatk_cli::run(&index).status, 0, "{name}");
        let sound = run(text);
        assert_eq!(sound.0, 0, "{tool} {name}: {}", sound.1);
        for (line, spoilt) in unread {
            assert_eq!(run(&text.replace(line, spoilt)), sound, "{tool} {name}");
        }
        let (status, message) = run(&text.replace(read.0, read.1));
        assert_eq!(status, 3, "{tool} {name}: {message}");
        assert!(
            message.contains("htsjdk.tribble.TribbleException$MalformedFeatureFile: Error parsing")
                || message.contains("GATKException: Exception thrown at chr1:"),
            "{tool} {name}: {message}"
        );
    }

    // `0/7` beside one ALT: nothing asks a known site for its genotypes.
    for name in ["sound.vcf", "spoilt.vcf"] {
        std::fs::write(path(name), vcf.1).expect("the track");
        let index = ["IndexFeatureFile", "-I", &path(name)].map(str::to_string);
        assert_eq!(gatk_cli::run(&index).status, 0, "{name}");
    }
    std::fs::write(path("spoilt.vcf"), vcf.1.replace("0/1", "0/7")).expect("the track");
    let sound = recalibrate(&dir, "sound", &path("sound.vcf"));
    assert_eq!(sound.0, 0, "{}", sound.1);
    assert_eq!(recalibrate(&dir, "spoilt", &path("spoilt.vcf")), sound);
}

/// Two lines have changed places since the file was indexed. A query of GATK's goes through the
/// block its index names up to the first line past the query, so it misses what comes behind the
/// line that starts too far ahead: the counts and positions are GATK 4.7.0.0's on these files.
#[test]
fn a_file_edited_after_it_was_indexed_gives_what_its_index_finds() {
    let dir = scratch("gatk-cli-edited-after-indexing");
    let bases = bases();
    write_reference(&dir, &bases);
    write_bam(&dir, &bases);
    let path = |name: &str| dir.join(name).to_string_lossy().to_string();
    let vcf = sites_vcf(true);
    let bed: String = (vcf.lines().filter(|line| !line.starts_with('#')))
        .map(|line| {
            let mut fields = line.split('\t');
            let contig = fields.next().expect("a contig");
            let end: i32 = fields
                .next()
                .expect("a position")
                .parse()
                .expect("a number");
            format!("{contig}\t{}\t{end}\n", end - 1)
        })
        .collect();
    let edited = |text: &str| {
        let mut lines: Vec<&str> = text.split_inclusive('\n').collect();
        let place = |lines: &[&str], position: &str| {
            let on = |line: &&str| line.starts_with(&format!("chr1\t{position}\t"));
            lines.iter().position(on).expect("a line")
        };
        let (from, to) = match text.starts_with('#') {
            true => (place(&lines, "1001"), place(&lines, "2401")),
            false => (place(&lines, "1000"), place(&lines, "2400")),
        };
        assert_eq!(lines[from].len(), lines[to].len());
        lines.swap(from, to);
        lines.concat()
    };
    for (name, text) in [("sites.bed", &bed), ("sites.vcf", &vcf)] {
        for name in [name.to_string(), format!("{name}.gz")] {
            let write = |text: &str| {
                let bytes = match name.ends_with(".gz") {
                    true => bgzip(text),
                    false => text.as_bytes().to_vec(),
                };
                std::fs::write(path(&name), bytes).expect("the sites");
            };
            write(text);
            let index = ["IndexFeatureFile", "-I", &path(&name)].map(str::to_string);
            assert_eq!(gatk_cli::run(&index).status, 0, "{name}");
            write(&edited(text));
        }
    }
    // A line that is long and out of order: the reads it is behind a later site for miss it.
    std::fs::write(path("long.bed"), &bed).expect("the sites");
    let index = ["IndexFeatureFile", "-I", &path("long.bed")].map(str::to_string);
    assert_eq!(gatk_cli::run(&index).status, 0);
    let long = bed.replace("chr1\t1000\t1001\n", "chr1\t-099\t1201\n");
    std::fs::write(path("long.bed"), long).expect("the sites");
    std::fs::write(path("calls.vcf"), &vcf).expect("the calls");
    std::fs::write(path("sound.vcf"), &vcf).expect("the sites");
    let index = ["IndexFeatureFile", "-I", &path("sound.vcf")].map(str::to_string);
    assert_eq!(gatk_cli::run(&index).status, 0);

    // What the known sites leave to count: `RecalTable0`'s observations.
    let observations = |table: &str| -> u32 {
        let table = table
            .split("#:GATKTable:RecalTable0")
            .nth(1)
            .expect("the table");
        (table.lines().skip(2).take_while(|line| !line.is_empty()))
            .map(|line| {
                let count = line.split_whitespace().nth_back(1).expect("a count");
                count.parse::<u32>().expect("a number")
            })
            .sum()
    };
    // The positions of a file's first column of numbers, of those on chr1.
    let positions = |text: &str, contains: &str| -> Vec<u32> {
        (text.lines())
            .filter(|line| line.starts_with("chr1\t") && line.contains(contains))
            .map(|line| line.split('\t').nth(1).expect("a position"))
            .map(|position| position.parse().expect("a number"))
            .collect()
    };
    let run = |command: &str, track: &str| -> String {
        let argv: Vec<String> = (command.split_whitespace())
            .map(|word| match word {
                "{T}" => path(track),
                "{O}" => path("out.vcf"),
                word if word.contains('.') => path(word),
                word => word.to_string(),
            })
            .collect();
        let run = gatk_cli::run(&argv);
        assert_eq!(run.status, 0, "{command} {track}: {}", run.stderr);
        std::fs::read_to_string(path("out.vcf")).expect("the output")
    };
    let (status, table) = recalibrate(&dir, "sound", &path("sound.vcf"));
    assert_eq!((status, observations(&table)), (0, 3505), "{table}");
    let steps = |from: u32, to: u32| (from..=to).step_by(40);
    for (name, counted, first) in [
        ("sites.bed", 3574, 961),
        ("sites.bed.gz", 3574, 961),
        ("sites.vcf", 3574, 961),
        ("sites.vcf.gz", 3574, 961),
        ("long.bed", 3176, 2361),
    ] {
        let (status, table) = recalibrate(&dir, name, &path(name));
        assert_eq!((status, observations(&table)), (0, counted), "{name}");
        let mask = "VariantFiltration -V calls.vcf -O {O} --mask-name M --mask {T}";
        let expected: Vec<u32> = steps(41, first).chain(steps(2401, 2921)).collect();
        assert_eq!(positions(&run(mask, name), "\tM\t"), expected, "{name}");
        if name.contains("vcf") {
            let intervals = "-L chr1:900-1100 -L chr1:2300-2500";
            let select = format!("SelectVariants -V {{T}} -O {{O}} {intervals}");
            let selected = positions(&run(&select, name), "");
            assert_eq!(selected, [921, 961, 2321, 2361, 2401, 2441, 2481], "{name}");
            let count = format!("CountVariants -V {{T}} -O {{O}} {intervals}");
            assert_eq!(run(&count, name), "7", "{name}");
            // Read a long way at once and not query by query: refused, not answered otherwise.
            let argv = [
                "FastaAlternateReferenceMaker",
                "-R",
                &path("reference.fasta"),
                "-V",
                &path("sound.vcf"),
                "--snp-mask",
                &path(name),
                "-O",
                &path("out.fasta"),
            ];
            let run = gatk_cli::run(&argv.map(str::to_string));
            assert_eq!(run.status, 3, "{name}: {}", run.stderr);
            let words = "cannot be read as its index says";
            assert!(run.stderr.contains(words), "{name}: {}", run.stderr);
        }
    }
}

/// The line of c1:430000 says 600000 since the file was indexed: past the last interval, and in the
/// block of the first. The queries of the later intervals start behind it, and GATK 4.7.0.0 counts
/// 22 records. A walk that stops at that line counts 21.
#[test]
fn a_line_moved_past_the_last_interval_does_not_end_the_walk() {
    let dir = scratch("gatk-cli-moved-past-the-end");
    let path = |name: &str| dir.join(name).to_string_lossy().to_string();
    let positions = (300_000..=440_000).step_by(500).chain([440_100, 479_800]);
    let positions = positions.chain((480_000..650_000).step_by(500));
    let sound = positions.fold(
        "##fileformat=VCFv4.2\n##contig=<ID=c1,length=1000000>\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
            .to_string(),
        |text, at| text + &format!("c1\t{at}\trs{at}\tA\tC\t50\tPASS\tAF=0.1;AC=1;AN=10\n"),
    );
    let edited = sound.replace("c1\t430000\t", "c1\t600000\t");
    assert_eq!(sound.len(), edited.len());
    let run = |args: &[&str]| {
        let run = gatk_cli::run(&args.iter().map(|arg| arg.to_string()).collect::<Vec<_>>());
        assert_eq!(run.status, 0, "{args:?}: {}", run.stderr);
    };
    for name in ["moved.vcf", "moved.vcf.gz"] {
        let input = path(name);
        let write = |text: &str| {
            let bytes = match name.ends_with(".gz") {
                true => bgzip(text),
                false => text.as_bytes().to_vec(),
            };
            std::fs::write(&input, bytes).expect("the variants");
        };
        write(&sound);
        run(&["IndexFeatureFile", "-I", &input]);
        write(&edited);
        let count = path("count.txt");
        let mut args = vec!["CountVariants", "-V", &input, "-O", &count];
        for interval in ["c1:400000-410000", "c1:440050-440300", "c1:479600-479900"] {
            args.extend(["-L", interval]);
        }
        run(&args);
        assert_eq!(
            std::fs::read_to_string(&count).expect("a count"),
            "22",
            "{name}"
        );
    }
}
