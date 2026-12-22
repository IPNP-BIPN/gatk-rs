//! Every sort of the Spark tools gives the same files whether its reads fit in memory or not, and a
//! pipeline keeps no more of its reads on disk than it must.

use gatk_tools::external_sort::MOST_BUDGET;
use std::collections::BTreeMap;
use std::fmt::Write;
use std::path::Path;
use std::sync::atomic::Ordering;

const HEADER: &str = "@SQ\tSN:chr1\tLN:100000\n@SQ\tSN:chr2\tLN:50000\n\
                      @RG\tID:g1\tSM:s\tLB:l1\n@RG\tID:g2\tSM:s\tLB:l2\n@RG\tID:g3\tSM:s\n";

/// Pairs, fragments, secondary and unplaced reads, many of them duplicates, the fragments of the
/// name `one` where there is one.
fn reads(by_name: bool, one: Option<&str>) -> String {
    let mut lines = Vec::new();
    for at in 0..240 {
        let (start, group) = (1000 + at % 7, 1 + at % 3);
        let quality = char::from(b'5' + (at % 11) as u8);
        let tail = |more: &str| {
            let qualities = quality.to_string().repeat(10);
            format!("ACGTTGCATG\t{qualities}\tRG:Z:g{group}\tNM:i:{at}{more}")
        };
        let name = format!("M:1:F:1:1101:{}:{at}", at * 40);
        let mate = start + 200;
        let mut line = |contig, start, fields: String| lines.push((contig, start, fields));
        match at % 6 {
            0..=2 => {
                let hit = if at % 4 == 0 { "\tHI:i:2" } else { "" };
                let place = format!("99\tchr1\t{start}\t60\t10M\t=\t{mate}\t210");
                line(1, start, format!("{name}\t{place}\t{}", tail(hit)));
                let place = format!("147\tchr1\t{mate}\t60\t10M\t=\t{start}\t-210");
                let original = tail("\tOQ:Z:IIIIIIIII5");
                line(1, mate, format!("{name}\t{place}\t{original}"));
                let place = format!("355\tchr2\t{start}\t0\t10M\tchr1\t{mate}\t0");
                line(2, start, format!("{name}\t{place}\t{}", tail("\tHI:i:3")));
            }
            3 => {
                let place = format!("16\tchr1\t{start}\t30\t2S8M\t*\t0\t0");
                line(1, start, format!("{name}\t{place}\t{}", tail("")));
            }
            4 => line(
                3,
                0,
                format!("{name}\t4\t*\t0\t0\t*\t*\t0\t0\t{}", tail("")),
            ),
            _ => {
                let place = format!("0\tchr1\t{start}\t60\t10M\t*\t0\t0");
                line(
                    1,
                    start,
                    format!("{}\t{place}\t{}", one.unwrap_or(&name), tail("\tHI:i:1")),
                );
            }
        }
    }
    if by_name {
        lines.sort_by(|a, b| a.2.split('\t').next().cmp(&b.2.split('\t').next()));
    } else {
        lines.sort_by_key(|(contig, start, _)| (*contig, *start));
    }
    let order = if by_name { "queryname" } else { "coordinate" };
    let mut text = format!("@HD\tVN:1.6\tSO:{order}\n{HEADER}");
    for (_, _, line) in lines {
        writeln!(text, "{line}").unwrap();
    }
    text
}

fn files(dir: &Path, found: &mut BTreeMap<String, Vec<u8>>) {
    for entry in std::fs::read_dir(dir).expect("the outputs") {
        let path = entry.expect("an output").path();
        if path.is_dir() {
            files(&path, found);
        } else {
            let name = path.display().to_string();
            found.insert(name, std::fs::read(&path).expect("an output"));
        }
    }
}

#[test]
fn a_sort_that_spills_writes_what_one_in_memory_does() {
    let dir = std::env::temp_dir().join(format!("gatk-cli-spills-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    let out = dir.join("out");
    std::fs::create_dir_all(&out).expect("a scratch directory");
    // Qualities that SAM text has room for and a BAM record has not, once they are the read's.
    let short = reads(false, Some("one")).replace("OQ:Z:IIIIIIIII5", "OQ:Z:IIII");
    let inputs = [
        ("place", reads(false, Some("one"))),
        ("name", reads(true, Some("one"))),
        ("short", short),
        ("place_marked", reads(false, None)),
        ("name_marked", reads(true, None)),
    ];
    let run = |line: &str| {
        let _ = std::fs::remove_dir_all(&out);
        std::fs::create_dir_all(&out).expect("the output directory");
        let line = line.replace("{d}", &dir.to_string_lossy());
        let args: Vec<String> = line.split(' ').map(str::to_string).collect();
        let outcome = gatk_cli::run(&args);
        assert_eq!(outcome.status, 0, "{line}: {}", outcome.stderr);
        let mut found = BTreeMap::new();
        files(&out, &mut found);
        // The metrics name the time they were started at.
        for (_, text) in found.iter_mut().filter(|(name, _)| name.ends_with(".txt")) {
            *text = String::from_utf8_lossy(text)
                .lines()
                .filter(|line| !line.starts_with('#'))
                .collect::<String>()
                .into();
        }
        found
    };
    for (name, text) in inputs {
        std::fs::write(dir.join(format!("{name}.sam")), text).expect("an input");
        run(&format!(
            "PrintReadsSpark -I {{d}}/{name}.sam -O {{d}}/out/o.bam"
        ));
        std::fs::rename(out.join("o.bam"), dir.join(format!("{name}.bam"))).expect("a BAM");
    }
    let marks = "MarkDuplicatesSpark -O {d}/out/o.bam -M {d}/out/m.txt -I {d}/";
    for line in [
        "SortSamSpark -I {d}/name.bam -O {d}/out/o.bam",
        "SortSamSpark -I {d}/name.bam -O {d}/out/o.bam --num-reducers 3",
        "SortSamSpark -I {d}/place.bam -O {d}/out/o.bam -SO queryname",
        "SortSamSpark -I {d}/place.bam -O {d}/out/o.sam -SO queryname",
        "RevertSamSpark -I {d}/place.bam -O {d}/out/o.bam",
        "RevertSamSpark -I {d}/place.bam -O {d}/out/o.bam --sanitize true --keep-first-duplicate true",
        "RevertSamSpark -I {d}/name.bam -O {d}/out/o.bam --sanitize true",
        "RevertSamSpark -I {d}/place.bam -O {d}/out --output-by-readgroup true",
        "RevertSamSpark -I {d}/place.bam -O {d}/out --output-by-readgroup true --sanitize true",
        "RevertSamSpark -I {d}/place.bam -O {d}/out --output-by-readgroup true --output-by-readgroup-file-format sam",
        "RevertSamSpark -I {d}/short.bam -O {d}/out/o.sam",
        "RevertSamSpark -I {d}/short.bam -O {d}/out --output-by-readgroup true --output-by-readgroup-file-format sam",
        "CompareDuplicatesSpark -I {d}/place.bam -I2 {d}/name.bam -O {d}/out/1.bam -O2 {d}/out/2.bam",
        "ExtractOriginalAlignmentRecordsByNameSpark -I {d}/place.bam --read-name-file {d}/names -O {d}/out/o.bam --invert-match true",
        "PathSeqFilterSpark -I {d}/place.bam --paired-output {d}/out/p.bam --unpaired-output {d}/out/u.bam --skip-quality-filters true",
        "PathSeqFilterSpark -I {d}/name.bam --paired-output {d}/out/p.bam --unpaired-output {d}/out/u.bam --skip-quality-filters true --filter-duplicates false",
        &format!("{marks}place_marked.bam"),
        &format!("{marks}name_marked.bam --duplicate-tagging-policy All"),
        &format!("{marks}name_marked.bam --flowbased true"),
        &format!("{marks}place_marked.bam --remove-sequencing-duplicates true --num-reducers 2"),
    ] {
        std::fs::write(dir.join("names"), "one\n").expect("the names");
        MOST_BUDGET.store(usize::MAX, Ordering::Relaxed);
        let in_memory = run(line);
        // A run for each read, then runs of a few.
        for budget in [0, 5000] {
            MOST_BUDGET.store(budget, Ordering::Relaxed);
            // Not `assert_eq`, whose message would be the files.
            assert!(run(line) == in_memory, "{line} with {budget} bytes");
        }
    }
    let _ = std::fs::remove_dir_all(&dir);
}

/// Inflated, the reads of a genome are eight times its BAM, which the disk may not have room for.
#[test]
fn the_reads_of_a_pipeline_are_deflated_between_its_steps() {
    let dir = std::env::temp_dir().join(format!("gatk-cli-pipeline-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).expect("a scratch directory");
    let bases = "ACGTTGCA".repeat(75);
    let mut sam = String::from(
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:600\n\
         @RG\tID:g1\tSM:s\tLB:l1\tPL:ILLUMINA\tPU:u1\n",
    );
    // 3 MB of records.
    for at in 0..6000 {
        let start = at / 60;
        let (read, qualities) = (&bases[start..start + 300], "?".repeat(300));
        let place = format!("0\tchr1\t{}\t60\t300M\t*\t0\t0", start + 1);
        writeln!(sam, "r{at}\t{place}\t{read}\t{qualities}\tRG:Z:g1").unwrap();
    }
    for (name, text) in [
        ("in.sam", sam.as_str()),
        ("ref.fasta", &format!(">chr1\n{bases}\n")),
        ("ref.fasta.fai", "chr1\t600\t6\t600\t601\n"),
        ("ref.dict", "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:600\n"),
        (
            "sites.vcf",
            "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n",
        ),
    ] {
        std::fs::write(dir.join(name), text).expect("an input");
    }
    let sites = dir.join("sites.vcf").to_string_lossy().to_string();
    let index = gatk_cli::run(&["IndexFeatureFile".to_string(), "-I".into(), sites]);
    assert_eq!(index.status, 0, "{}", index.stderr);
    // No file past a thousand blocks, of 512 bytes or of 1024 as the shell has it.
    let line = "ulimit -f 1000 && exec \"$0\" ReadsPipelineSpark -I in.sam -R ref.fasta \
                --known-sites sites.vcf -O out.vcf --tmp-dir .";
    let output = std::process::Command::new("sh")
        .args(["-c", line, env!("CARGO_BIN_EXE_gatk-rs")])
        .current_dir(&dir)
        .output()
        .expect("the tool runs");
    let written = std::fs::metadata(dir.join("out.vcf")).is_ok();
    let _ = std::fs::remove_dir_all(&dir);
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(output.status.success(), "{}: {stderr}", output.status);
    assert!(written, "{stderr}");
}
