//! What a byte above 127 becomes between a VCF read and a VCF written, as GATK 4.7.0.0 answered.
//!
//! htsjdk reads the text as UTF-8, a byte that is none becoming U+FFFD, and writes ISO-8859-1, a
//! character that has no byte there becoming `?`. A query of a tabix index reads a character from each
//! byte, so those records keep theirs, and a copy of the blocks keeps all.

fn run(args: &[&str]) -> (i32, String) {
    let args: Vec<String> = args.iter().map(|arg| arg.to_string()).collect();
    let outcome = gatk_cli::run(&args);
    (outcome.status, outcome.stderr)
}

/// A header line, a sample and an INFO value that hold `letter`.
fn text(letter: &[u8]) -> Vec<u8> {
    let head = b"##fileformat=VCFv4.2\n##date=d\xffcembre\n##INFO=<ID=S,Number=1,Type=String,Description=\"x\">\n##FORMAT=<ID=GT,Number=1,Type=String,Description=\"x\">\n##contig=<ID=chr1,length=1000>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tn\xff\n";
    let record = b"chr1\t10\t.\tA\tC\t50\t.\tS=v\xff\tGT\t0/1\n";
    let mut out = Vec::new();
    for byte in head.iter().chain(record) {
        match byte {
            0xff => out.extend_from_slice(letter),
            byte => out.push(*byte),
        }
    }
    out
}

/// What stands for the letter in the date, the sample's name and the record of a VCF.
fn letters(path: &str) -> [Vec<u8>; 3] {
    let bytes = std::fs::read(path).expect("the output");
    let bytes = if path.ends_with(".gz") {
        gatk_engine::bgzf::decompress_all(&bytes).expect("BGZF")
    } else {
        bytes
    };
    let line = |start: &[u8]| {
        let mut lines = bytes.split(|byte| *byte == b'\n');
        lines
            .find(|line| line.starts_with(start))
            .expect("the line")
    };
    let between = |line: &[u8], before: &[u8], after: &[u8]| {
        let at = line.windows(before.len()).position(|at| at == before);
        let from = at.expect("what stands before") + before.len();
        let rest = &line[from..];
        let to = rest.windows(after.len().max(1)).position(|at| at == after);
        rest[..to.unwrap_or(rest.len())].to_vec()
    };
    [
        between(line(b"##date"), b"=d", b"cembre"),
        between(line(b"#CHROM"), b"FORMAT\tn", b""),
        between(line(b"chr1"), b"S=v", b"\t"),
    ]
}

#[test]
fn the_bytes_are_gatks() {
    let dir = std::env::temp_dir().join("gatk-cli-vcf-bytes-above-127");
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).expect("a scratch directory");
    let path = |name: &str| dir.join(name).to_string_lossy().to_string();
    let every = |bytes: &[u8]| [bytes.to_vec(), bytes.to_vec(), bytes.to_vec()];
    for (case, letter, written, shown) in [
        ("latin1", &b"\xe9"[..], &b"?"[..], "\u{fffd}"),
        ("utf8", "\u{e9}".as_bytes(), b"\xe9", "\u{e9}"),
        ("wide", "\u{2192}".as_bytes(), b"?", "\u{2192}"),
    ] {
        for end in ["vcf", "vcf.gz"] {
            let input = path(&format!("{case}.{end}"));
            let mut bytes = text(letter);
            if end == "vcf.gz" {
                let level = gatk_engine::bgzf::HTSJDK_COMPRESSION_LEVEL;
                bytes = gatk_engine::bgzf::compress(&bytes, level).expect("compressed");
            }
            std::fs::write(&input, bytes).expect("the input");
            let (status, stderr) = run(&["IndexFeatureFile", "-I", &input]);
            assert_eq!(status, 0, "{input}: {stderr}");
            for out in ["vcf", "vcf.gz"] {
                let output = path(&format!("{case}.{end}.out.{out}"));
                for (args, expected) in [
                    (
                        &["SelectVariants", "-V", &input, "-O", &output][..],
                        every(written),
                    ),
                    (
                        &["VariantFiltration", "-V", &input, "-O", &output],
                        every(written),
                    ),
                    (&["MergeVcfs", "-I", &input, "-O", &output], every(written)),
                    (
                        &["SelectVariants", "-V", &input, "-O", &output, "-L", "chr1"],
                        if end == "vcf.gz" {
                            [written.to_vec(), written.to_vec(), letter.to_vec()]
                        } else {
                            every(written)
                        },
                    ),
                ] {
                    let (status, stderr) = run(args);
                    assert_eq!(status, 0, "{args:?}: {stderr}");
                    assert_eq!(letters(&output), expected, "{args:?}");
                    // The index written with it says where its lines are.
                    let (status, stderr) = run(&["CountVariants", "-V", &output, "-L", "chr1"]);
                    if !args[0].starts_with("Merge") {
                        assert_eq!(status, 0, "{args:?}: {stderr}");
                    }
                }
            }
            let table = path("table");
            let args = ["VariantsToTable", "-V", &input, "-F", "S", "-O", &table];
            let (status, stderr) = run(&args);
            assert_eq!(status, 0, "{stderr}");
            let read = std::fs::read_to_string(&table).expect("the table");
            assert_eq!(read, format!("S\nv{shown}\n"));
        }
        // The copy of the blocks.
        let (input, output) = (path(&format!("{case}.vcf.gz")), path("gathered.vcf.gz"));
        let args = [
            "GatherVcfsCloud",
            "-I",
            &input,
            "--gather-type",
            "BLOCK",
            "-O",
            &output,
        ];
        let (status, stderr) = run(&args);
        assert_eq!(status, 0, "{stderr}");
        assert_eq!(letters(&output), every(letter), "{case}");
    }
    let _ = std::fs::remove_dir_all(&dir);
}
