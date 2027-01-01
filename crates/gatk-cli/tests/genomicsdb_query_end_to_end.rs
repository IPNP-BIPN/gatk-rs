//! `GenotypeGVCFs`, `GnarlyGenotyper` and `SelectVariants` over a `gendb://` workspace, replayed
//! against GATK 4.7.0.0.
//!
//! Golden from `tools/readfilter-conformance/GenomicsDBQueryDump.java`, which imports the shared
//! corpus's `cg_a`, `cg_b` and `cg_c` into a workspace and records each caller's output VCF or why
//! it failed. The replay imports the same inputs with the port's own `GenomicsDBImport` and runs
//! the same command lines. The import's `Date`, which the workspace's header carries into every
//! output, is masked on both sides, and so is the run's directory.
//!
//! All of it is skipped until a CI run has produced the golden. The refusals that are the port's
//! own are checked beside the replay, since the reference has nothing to say about them.

use gatk_corpus as corpus;

/// Where the golden lands once a CI run has produced it.
const GOLDEN: &str = "../gatk-tools/tests/data/genomicsdb_query.txt.gz";

const PORT_OWN: &str = "This message is the port's own and not GATK's.";

fn unescape(text: &str) -> String {
    let mut out = String::with_capacity(text.len());
    let mut characters = text.chars();
    while let Some(character) = characters.next() {
        if character != '\\' {
            out.push(character);
            continue;
        }
        match characters.next() {
            Some('t') => out.push('\t'),
            Some('n') => out.push('\n'),
            Some('\\') => out.push('\\'),
            Some(other) => {
                out.push('\\');
                out.push(other);
            }
            None => out.push('\\'),
        }
    }
    out
}

/// The dump's `masked`: the run's directory and every `Date="..."`.
fn masked(text: &str, cwd: &str) -> String {
    let text = text.replace(&format!("{cwd}/"), "<cwd>/");
    let mut out = String::with_capacity(text.len());
    let mut rest = text.as_str();
    while let Some(at) = rest.find("Date=\"") {
        let (before, after) = rest.split_at(at + "Date=\"".len());
        out.push_str(before);
        out.push_str("<masked>");
        let end = after.find('"').expect("a closed Date");
        rest = &after[end..];
    }
    out.push_str(rest);
    out
}

fn replay(text: &str, root: &std::path::Path) {
    std::fs::create_dir_all(root.join("genomicsdb-query-dump/out")).expect("a scratch directory");
    std::env::set_current_dir(root).expect("the scratch directory");
    let cwd = std::env::current_dir()
        .expect("a cwd")
        .display()
        .to_string();

    let mut labels = Vec::new();
    for line in text.lines() {
        let fields: Vec<&str> = line.splitn(3, '\t').collect();
        match fields[..] {
            ["input", name, encoded] => {
                let path = format!("genomicsdb-query-dump/{name}");
                std::fs::write(&path, corpus::decode_base64(encoded)).expect("a fixture");
                if name.ends_with(".g.vcf") {
                    let ran = gatk_cli::run(&["IndexFeatureFile", "-I", &path].map(String::from));
                    assert_eq!(ran.status, 0, "{}", ran.stderr);
                }
            }
            ["argv", label, _] => labels.push(label.to_string()),
            _ => {}
        }
    }
    assert!(!labels.is_empty(), "the golden holds no runs");

    let row = |kind: &str, label: &str| -> Option<String> {
        let prefix = format!("{kind}\t{label}\t");
        text.lines()
            .find(|line| line.starts_with(&prefix))
            .map(|line| unescape(&line[prefix.len()..]))
    };
    let mut failures = Vec::new();
    for label in &labels {
        let argv: Vec<String> = row("argv", label)
            .expect("a command line")
            .split('\t')
            .map(str::to_string)
            .collect();
        let ran = gatk_cli::run(&argv);
        let stderr = masked(&ran.stderr, &cwd);
        if let Some(error) = row("error", label) {
            let (class, message) = error.split_once(':').unwrap_or((error.as_str(), ""));
            let status = if class.starts_with("org.broadinstitute.barclay") {
                1
            } else if class.contains("hellbender.exceptions.UserException") {
                2
            } else {
                3
            };
            if ran.status != status
                || (message != "null" && !stderr.contains(message))
                || (status == 3 && !stderr.contains(class))
            {
                failures.push(format!(
                    "{label}: status {}, reference refused with {error:?}; stderr {stderr:?}",
                    ran.status
                ));
            }
            continue;
        }
        if ran.status != 0 {
            failures.push(format!("{label}: status {}: {stderr}", ran.status));
            continue;
        }
        let Some(expected) = row("out", label) else {
            continue;
        };
        let output = format!("genomicsdb-query-dump/out/{label}.vcf");
        let produced = masked(&std::fs::read_to_string(&output).unwrap_or_default(), &cwd);
        if produced != expected {
            let at = produced
                .lines()
                .zip(expected.lines())
                .position(|(ours, theirs)| ours != theirs)
                .unwrap_or(produced.lines().count().min(expected.lines().count()));
            failures.push(format!(
                "{label}: line {} is {:?}, reference {:?}",
                at + 1,
                produced.lines().nth(at),
                expected.lines().nth(at)
            ));
        }
    }
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}

/// What this port refuses says so and is not a user error of GATK's.
fn refusals() {
    let dump = "genomicsdb-query-dump";
    let to = |list: &[&str]| -> Vec<String> { list.iter().map(|s| (*s).to_string()).collect() };
    let reference = format!("{dump}/cgv_ref.fasta");
    let select = |variant: &str, extra: &[&str]| -> Vec<String> {
        let mut argv = to(&[
            "SelectVariants",
            "-R",
            &reference,
            "-V",
            variant,
            "-O",
            &format!("{dump}/out/refused.vcf"),
        ]);
        argv.extend(to(extra));
        argv
    };
    // The BCF codec is read, not refused: its records are the reference's, measured in gatk-tools.
    let bcf = gatk_cli::run(&select(
        &format!("gendb://{dump}/ws"),
        &["--genomicsdb-use-bcf-codec"],
    ));
    assert_eq!(bcf.status, 0, "bcf-codec: {}", bcf.stderr);
    let ran = gatk_cli::run(&select("gendb.gs://bucket/ws", &[]));
    assert_ne!(ran.status, 0);
    assert!(ran.stderr.contains(PORT_OWN), "cloud: {}", ran.stderr);
    // The tools of several inputs read no workspace yet.
    let out = format!("{dump}/out/refused.vcf");
    let workspace = format!("gendb://{dump}/ws");
    let ran = gatk_cli::run(&to(&[
        "CombineGVCFs",
        "-R",
        &reference,
        "-V",
        &workspace,
        "-O",
        &out,
    ]));
    assert_eq!(ran.status, 3, "{}", ran.stderr);
    assert!(ran.stderr.contains(PORT_OWN), "several: {}", ran.stderr);
}

/// The samples read the same however they were laid out: a fragment for each batch, one more by an
/// update, both contigs in one array. The golden's `select` run is the reference's reading.
fn layouts(text: &str, root: &std::path::Path) {
    let prefix = "out\tselect\t";
    let expected = (text.lines())
        .find_map(|line| line.strip_prefix(prefix))
        .map(unescape)
        .expect("the golden's selection");
    // The import's own command line is in the header.
    let content = |vcf: &str| -> Vec<String> {
        (vcf.lines())
            .filter(|line| !line.starts_with("##GATKCommandLine"))
            .map(str::to_string)
            .collect()
    };
    let run = |command: String| {
        let argv: Vec<String> = command.split(' ').map(str::to_string).collect();
        let ran = gatk_cli::run(&argv);
        assert_eq!(ran.status, 0, "{command}: {}", ran.stderr);
    };
    let dump = "genomicsdb-query-dump";
    let input = |sample: &str| format!(" -V {dump}/{sample}.g.vcf");
    let (a, b, c) = (input("cg_a"), input("cg_b"), input("cg_c"));
    let merge = "--merge-contigs-into-num-partitions";
    for (name, options, update) in [
        ("batches", "--batch-size 1".to_string(), false),
        ("update", String::new(), true),
        ("merged", format!("{merge} 1"), false),
        ("merged-update", format!("{merge} 1 --batch-size 1"), true),
        ("merged-apart", format!("{merge} 2"), true),
    ] {
        let workspace = format!("{dump}/ws-{name}");
        let options = format!("GenomicsDBImport -L chr1 -L chr2 {options}");
        let options = options.trim_end();
        let samples = if update {
            format!("{a}{b}")
        } else {
            format!("{a}{b}{c}")
        };
        run(format!(
            "{options}{samples} --genomicsdb-workspace-path {workspace}"
        ));
        if name == "merged-apart" {
            let arrays = ["0", "1"].map(|array| format!("{workspace}/{array}/__array_schema.tdb"));
            assert!(arrays
                .iter()
                .all(|array| std::path::Path::new(array).is_file()));
        }
        if update {
            run(format!(
                "GenomicsDBImport{c} --genomicsdb-update-workspace-path {workspace}"
            ));
        }
        let output = format!("{dump}/out/{name}.vcf");
        run(format!(
            "SelectVariants -R {dump}/cgv_ref.fasta -V gendb://{workspace} -O {output} \
             --add-output-vcf-command-line false"
        ));
        let produced = std::fs::read_to_string(&output).expect("the selection");
        let produced = masked(&produced, &root.display().to_string());
        assert_eq!(content(&produced), content(&expected), "{name}");
    }
}

#[test]
fn the_callers_read_the_workspace_as_the_reference_does() {
    let root = std::env::temp_dir().join("gatk-cli-genomicsdb-query");
    let _ = std::fs::remove_dir_all(&root);
    std::fs::create_dir_all(&root).expect("a scratch directory");
    let root = root.canonicalize().expect("a scratch directory");
    let golden = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join(GOLDEN);
    if !golden.exists() {
        eprintln!("skipping: {GOLDEN} is frozen from a CI run");
        return;
    }
    let text = corpus::read_golden(&golden);
    replay(&text, &root);
    refusals();
    layouts(&text, &root);
    let (plain, all) = plain_records_are_inert(
        "genomicsdb-query-dump/ws",
        "genomicsdb-query-dump/cgv_ref.fasta",
    );
    assert!(plain > 0 && plain < all, "{plain} plain records of {all}");
}

/// A query cut into pieces is the query: over reference blocks and SNPs, where each piece starts from
/// the calls the one before leaves, and over deletions with a SNP inside. The import ends these before
/// the SNP but for their first cell, so a piece that begins in one finds another end than the query,
/// and has to be scanned again.
#[test]
fn a_query_on_threads_is_the_query() {
    use gatk_tools::genomicsdb_query::{ExportOptions, Workspace};
    struct Bases;
    impl gatk_tools::gvcf_blocks::ReferenceBase for Bases {
        fn base(&mut self, _: &str, position: i64) -> u8 {
            b"ACGT"[position as usize % 4]
        }
    }
    let root = std::env::temp_dir().join(format!("gatk-cli-gendb-threads-{}", std::process::id()));
    std::fs::create_dir_all(&root).expect("a scratch directory");
    let root = root.canonicalize().expect("a scratch directory");
    let workspace = root.join("ws").display().to_string();
    let mut import = vec!["GenomicsDBImport".to_string()];
    for sample in 0..3 {
        let mut text = format!(
            "##fileformat=VCFv4.2\n\
             ##ALT=<ID=NON_REF,Description=\"Any\">\n\
             ##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"d\">\n\
             ##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"d\">\n\
             ##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"d\">\n\
             ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"d\">\n\
             ##FORMAT=<ID=MIN_DP,Number=1,Type=Integer,Description=\"d\">\n\
             ##FORMAT=<ID=PL,Number=G,Type=Integer,Description=\"d\">\n\
             ##INFO=<ID=DP,Number=1,Type=Integer,Description=\"d\">\n\
             ##INFO=<ID=END,Number=1,Type=Integer,Description=\"d\">\n\
             ##contig=<ID=chr1,length=1000000>\n\
             ##contig=<ID=chr2,length=1000000>\n\
             #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts{sample}\n"
        );
        let block = |contig: &str, start: usize, end: usize| {
            let depth = 10 + start % 23;
            format!(
                "{contig}\t{start}\t.\tA\t<NON_REF>\t.\t.\tEND={end}\tGT:DP:GQ:MIN_DP:PL\t\
                 0/0:{depth}:{depth}:{depth}:0,{depth},{}\n",
                depth * 9
            )
        };
        let variant = |contig: &str, start: usize, reference: &str, alternate: &str| {
            let quality = 20 + start % 41;
            format!(
                "{contig}\t{start}\t.\t{reference}\t{alternate},<NON_REF>\t{quality}\t.\tDP=9\t\
                 GT:AD:DP:GQ:PL\t0/1:4,5,0:9:{quality}:{quality},0,90,99,99,200\n"
            )
        };
        let mut start = 1 + sample;
        while start < 60_000 {
            let end = start + (start * 7 + sample) % 11;
            text += &match (start + sample) % 5 {
                0 => variant("chr1", start, "A", "C"),
                _ => block("chr1", start, end),
            };
            start = if (start + sample) % 5 == 0 {
                start + 1
            } else {
                end + 1
            };
        }
        let long = "A".repeat(80);
        for period in 0..3_500 {
            let start = 1 + period * 100 + sample * 33;
            text += &variant("chr2", start, &long, "A");
            text += &variant("chr2", start + 40, "A", "G");
            text += &block("chr2", start + 80, start + 99);
        }
        let path = root.join(format!("s{sample}.g.vcf")).display().to_string();
        std::fs::write(&path, text).expect("a fixture");
        let ran = gatk_cli::run(&["IndexFeatureFile", "-I", &path].map(String::from));
        assert_eq!(ran.status, 0, "{}", ran.stderr);
        import.extend(["-V".to_string(), path]);
    }
    let rest = ["-L", "chr1", "-L", "chr2", "--genomicsdb-workspace-path"];
    import.extend(rest.map(str::to_string));
    import.push(workspace.clone());
    let imported = gatk_cli::run(&import);
    assert_eq!(imported.status, 0, "{}", imported.stderr);
    // The same samples again, a fragment for each: the pieces of every fragment meet in the query.
    let batched = format!("{workspace}-batched");
    import.pop();
    import.extend([batched.clone(), "--batch-size".to_string(), "1".to_string()]);
    let imported = gatk_cli::run(&import);
    assert_eq!(imported.status, 0, "{}", imported.stderr);

    let open = |path: &str| Workspace::open(std::path::Path::new(path)).expect("the workspace");
    let (workspace, batched) = (open(&workspace), open(&batched));
    let options = ExportOptions {
        produce_gt: true,
        max_diploid_alt_alleles: 50,
        max_genotype_count: 1024,
        drop_plain_reference_blocks: None,
    };
    for array in workspace.arrays() {
        let whole = (array.start, array.end);
        for (begin, end) in [
            whole,
            (20_011, 290_000),
            (59_000, 59_500),
            (900_000, 900_001),
        ] {
            let mut expected = String::new();
            workspace
                .stream(array, begin, end, &options, &mut Bases, &mut expected)
                .expect("the query");
            for (workspace, threads) in [
                (&workspace, 1),
                (&workspace, 4),
                (&batched, 1),
                (&batched, 4),
            ] {
                let array = (workspace.arrays().iter())
                    .find(|other| other.contig == array.contig)
                    .expect("the array");
                let mut text = String::new();
                let (pieces, again) = workspace
                    .stream_on(
                        threads,
                        array,
                        begin,
                        end,
                        &options,
                        || Ok(Bases),
                        &mut |some| {
                            text += some;
                            some.clear();
                            Ok(())
                        },
                    )
                    .expect("the query");
                assert!(text == expected, "{} {begin}-{end}", array.contig);
                if (begin, end) == whole {
                    assert!(!text.is_empty());
                    let wanted = if threads == 1 { 1..2 } else { 3..20 };
                    assert!(wanted.contains(&pieces), "{pieces} pieces");
                    let every = if array.contig == "chr1" {
                        0
                    } else {
                        pieces - 1
                    };
                    assert_eq!(again, every, "{} of {pieces} pieces", array.contig);
                }
            }
        }
    }
    std::fs::remove_dir_all(&root).expect("the scratch directory");
}

/// Every record of a whole-workspace query, with GenotypeGVCFs' export options, that the plain
/// reference block grammar takes decodes and is an inert reference block: the guard of the
/// streamed GenotypeGVCFs, which never decodes such a record. The counts of plain records and
/// of all records.
fn plain_records_are_inert(workspace: &str, reference: &str) -> (usize, usize) {
    use gatk_tools::genomicsdb_query::{ExportOptions, Workspace};
    use gatk_tools::reference_confidence_merger::{is_plain_reference_block, Merger};
    struct Reference(gatk_engine::reference::ReferenceFileSource);
    impl gatk_tools::gvcf_blocks::ReferenceBase for Reference {
        fn base(&mut self, contig: &str, position: i64) -> u8 {
            self.0.base(contig, position as i32)
        }
    }
    let mut reference = Reference(
        gatk_engine::reference::ReferenceFileSource::open(std::path::Path::new(reference))
            .expect("the reference"),
    );
    let workspace = Workspace::open(std::path::Path::new(workspace)).expect("the workspace");
    let file =
        htsjdk_vcf::reader::read_vcf(&workspace.header().expect("the header")).expect("the header");
    let header = &file.header;
    let merger = Merger {
        header,
        annotations: Vec::new(),
        somatic: false,
        drop_somatic_filtering_annotations: false,
        call_genotypes: true,
    };
    assert!(merger.plain_reference_blocks_are_inert(header));
    let info_types = htsjdk_vcf::record_parse::InfoTypes::new(header);
    let samples = std::sync::Arc::<[String]>::from(header.samples.clone());
    let options = ExportOptions {
        produce_gt: true,
        max_diploid_alt_alleles: 50,
        max_genotype_count: 1024,
        drop_plain_reference_blocks: None,
    };
    let (mut plain, mut all) = (0, 0);
    // The lines a query that drops plain reference blocks must still write, in order.
    let mut kept = std::hash::DefaultHasher::new();
    let mut check = |text: &mut String| -> Result<(), String> {
        for line in text.lines() {
            all += 1;
            if !is_plain_reference_block(line, header.samples.len()) {
                std::hash::Hash::hash(line, &mut kept);
                continue;
            }
            plain += 1;
            let decoded = htsjdk_vcf::record_parse::decode_line_with(
                line,
                header,
                &info_types,
                all,
                file.codec_version,
            )
            .unwrap_or_else(|error| panic!("{line}: {}", error.message()))
            .expect("a record");
            let mut vc = decoded.variant;
            let block = decoded.genotype_block.expect("genotypes");
            let context = htsjdk_vcf::genotype_parse::GenotypeContext {
                line,
                header,
                version: file.codec_version,
                contig: &vc.contig,
                pos: vc.start,
                line_number: all,
            };
            let genotypes =
                htsjdk_vcf::genotype_parse::parse_genotypes(&block, &vc.alleles, &context)
                    .unwrap_or_else(|error| panic!("{line}: {}", error.message()));
            vc.genotypes = htsjdk_vcf::genotypes_context::GenotypesContext::lazy(
                genotypes,
                block,
                samples.clone(),
            );
            assert!(
                merger.is_inert_reference_block(&vc, &vc.contig, vc.start),
                "{line}"
            );
        }
        text.clear();
        Ok(())
    };
    let mut out = String::new();
    for array in workspace.arrays() {
        workspace
            .stream_with(
                array,
                array.start,
                array.end,
                &options,
                &mut reference,
                &mut out,
                &mut check,
            )
            .expect("the query");
    }
    // The same query, dropping them as it writes: every other line, in order, and no more.
    let dropping = ExportOptions {
        drop_plain_reference_blocks: Some(header.samples.len()),
        ..options
    };
    let mut written = std::hash::DefaultHasher::new();
    let mut lines = 0;
    let mut collect = |text: &mut String| -> Result<(), String> {
        for line in text.lines() {
            lines += 1;
            std::hash::Hash::hash(line, &mut written);
        }
        text.clear();
        Ok(())
    };
    for array in workspace.arrays() {
        workspace
            .stream_with(
                array,
                array.start,
                array.end,
                &dropping,
                &mut reference,
                &mut out,
                &mut collect,
            )
            .expect("the query");
    }
    assert_eq!(lines, all - plain);
    assert_eq!(
        std::hash::Hasher::finish(&written),
        std::hash::Hasher::finish(&kept)
    );
    (plain, all)
}

/// [`plain_records_are_inert`] at scale: `GATK_RS_GENOMICSDB` names a workspace and
/// `GATK_RS_REFERENCE` its reference.
#[test]
#[ignore]
fn every_plain_record_of_a_workspace_is_inert() {
    let workspace = std::env::var("GATK_RS_GENOMICSDB").expect("GATK_RS_GENOMICSDB");
    let reference = std::env::var("GATK_RS_REFERENCE").expect("GATK_RS_REFERENCE");
    let (plain, all) = plain_records_are_inert(&workspace, &reference);
    eprintln!("{plain} plain records of {all}");
}
