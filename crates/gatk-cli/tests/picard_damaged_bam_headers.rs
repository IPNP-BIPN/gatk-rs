//! The two Picard tools that copy a BAM's blocks refuse one whose header is damaged. They inflate
//! only the header's blocks, and what is left of a header must never pass for a BAM without reads:
//! GatherBamFiles would lose an input and end with success.
//!
//! The words are those of the Picard 3.5.0 in GATK 4.7.0.0, run on the same bytes.

use gatk_engine::bgzf::{compress, decompress_all};

fn args(list: &[&str]) -> Vec<String> {
    list.iter().map(|arg| (*arg).to_string()).collect()
}

#[test]
fn a_bam_without_a_whole_header_is_not_a_bam_without_reads() {
    let text = b"@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:chr1\tLN:1000\n";
    let head = [
        b"BAM\x01",
        &(text.len() as u32).to_le_bytes()[..],
        text,
        &[1, 0, 0, 0, 5, 0, 0, 0],
        b"chr1\0",
        &1000u32.to_le_bytes(),
    ]
    .concat();
    // The least a record can be: unmapped, named `r`, no bases.
    let mut record = vec![0u8; 38];
    record[0] = 34;
    record[4..12].fill(0xff);
    record[12] = 2;
    record[18] = 4;
    record[24..32].fill(0xff);
    record[36] = b'r';

    let dir = std::env::temp_dir().join(format!("damaged-bam-headers-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let put = |name: &str, plain: &[u8]| {
        let path = dir.join(name);
        std::fs::write(&path, compress(plain, 5).unwrap()).unwrap();
        path.to_str().unwrap().to_string()
    };
    let whole = put("whole.bam", &[&head[..], &record].concat());
    let out = dir.join("out.bam");
    let out = out.to_str().unwrap();

    let run = gatk_cli::run(&args(&[
        "GatherBamFiles",
        "-I",
        &whole,
        "-I",
        &whole,
        "-O",
        out,
    ]));
    assert_eq!(run.status, 0, "{}", run.stderr);
    let gathered = decompress_all(&std::fs::read(out).unwrap()).unwrap();
    assert_eq!(gathered, [&head[..], &record, &record].concat());

    let eof = |expected: usize, received: usize| {
        format!(
            "Premature EOF. Expected {expected} but only received {received}; BinaryCodec in \
             readmode; streamed file (filename not available)"
        )
    };
    let odd = [b"XYZ\x01", &head[4..], &record].concat();
    for (name, plain, refusal) in [
        ("nothing.bam", &head[..0], eof(4, 0)),
        ("text.bam", &head[..40], eof(text.len(), 32)),
        ("sequences.bam", &head[..head.len() - 6], eof(4, 3)),
        (
            "magic.bam",
            &odd[..],
            "java.io.IOException: Invalid BAM file header".to_string(),
        ),
    ] {
        let bad = put(name, plain);
        let before = std::fs::read(&bad).unwrap();
        for command in [
            &["GatherBamFiles", "-I", &whole, "-I", &bad, "-O", out][..],
            &["AddCommentsToBam", "-I", &bad, "-O", out, "-C", "new"],
            // Refused before the output, which is the input here, is touched.
            &["AddCommentsToBam", "-I", &bad, "-O", &bad, "-C", "new"],
        ] {
            let run = gatk_cli::run(&args(command));
            assert_eq!(run.status, 3, "{command:?}: {}", run.stderr);
            let refusal = format!("htsjdk.samtools.util.RuntimeEOFException: {refusal}");
            assert!(run.stderr.contains(&refusal), "{command:?}: {}", run.stderr);
        }
        assert_eq!(std::fs::read(&bad).unwrap(), before, "{name}");
    }
    std::fs::remove_dir_all(&dir).unwrap();
}

/// The header's text as `SAMTextHeaderCodec` takes it: STRICT, Picard's default, refuses the first
/// thing that is not as it should be, and SILENT goes on without it.
#[test]
fn a_headers_text_is_refused_when_strict_and_mended_when_silent() {
    const HD: &str = "@HD\tVN:1.6\tSO:unsorted\n";
    const SQ: &str = "@SQ\tSN:chr1\tLN:1000\n";
    // The lines in place of the usual two, what STRICT says of them if it refuses, and the header
    // SILENT writes.
    let cases = [
        (
            format!("{HD}@SQ\tSN:chr1\n"),
            Some("Error parsing SAM header. @SQ line missing LN tag. Line:\n@SQ\tSN:chr1; File "),
            format!("{HD}{SQ}"),
        ),
        (
            format!("@HD\tVN:1.6\tSO:mixed\n{SQ}"),
            Some("Found non-conforming header SO tag: mixed, exiting because VALIDATION_STRINGENCY=STRICT"),
            format!("@HD\tVN:1.6\tSO:unknown\n{SQ}"),
        ),
        (
            format!("@HD\tVN:1.6\tGO:mixed\n{SQ}"),
            Some("@HD line has non-conforming GO tag value: mixed.. Line:"),
            format!("@HD\tVN:1.6\tGO:mixed\n{SQ}"),
        ),
        (
            format!("{HD}{SQ}@RG\tID:a\n"),
            Some("@RG line missing SM tag. Line:"),
            format!("{HD}{SQ}@RG\tID:a\n"),
        ),
        (
            format!("{HD}{SQ}@RG\tID:a\tSM:s\tPI:x\n"),
            Some("PI is not numeric: x. Line:"),
            format!("{HD}{SQ}@RG\tID:a\tSM:s\tPI:x\n"),
        ),
        (
            format!("{HD}{SQ}@PG\tPN:a\n"),
            Some("@PG line missing ID tag. Line:"),
            format!("{HD}{SQ}"),
        ),
        (
            format!("{HD}{SQ}@XX\tPN:a\n"),
            Some("Unrecognized header record type. Line:"),
            format!("{HD}{SQ}"),
        ),
        (
            format!("{HD}{SQ}@PG\tID:a\tPN:\n"),
            Some("Problem parsing @PG key:value pair. Line:"),
            format!("{HD}{SQ}@PG\tID:a\n"),
        ),
        (
            format!("{HD}{SQ}@PG\tID:a\tID:b\n"),
            Some("Problem parsing @PG key:value pair ID:b clashes with ID:a. Line:"),
            format!("{HD}{SQ}@PG\tID:a\n"),
        ),
        (
            format!("{HD}{SQ}@PG\tID:a\tPNN:b\n"),
            Some("Problem parsing @PG key:value pair PNN:<value> key is not two characters. Line:"),
            format!("{HD}{SQ}@PG\tID:a\n"),
        ),
        // The text ends at the first line that is none of a header's.
        (format!("{HD}{SQ}\n@CO\tlost\n"), None, format!("{HD}{SQ}")),
        // Without an `@HD` line the header has the current version.
        (SQ.to_string(), None, format!("@HD\tVN:1.6\n{SQ}")),
    ];

    let dir = std::env::temp_dir().join(format!("bam-header-text-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let (input, output) = (dir.join("in.bam"), dir.join("out.bam"));
    let binary = [&[1, 0, 0, 0, 5, 0, 0, 0], &b"chr1\0"[..], &[0xe8, 3, 0, 0]].concat();
    for (text, refusal, mended) in cases {
        let head = [b"BAM\x01", &(text.len() as u32).to_le_bytes()[..]].concat();
        let plain = [&head[..], text.as_bytes(), &binary].concat();
        std::fs::write(&input, compress(&plain, 5).unwrap()).unwrap();
        for stringency in ["STRICT", "SILENT"] {
            let run = gatk_cli::run(&args(&[
                "AddCommentsToBam",
                "-I",
                input.to_str().unwrap(),
                "-O",
                output.to_str().unwrap(),
                "-C",
                "new",
                "--VALIDATION_STRINGENCY",
                stringency,
            ]));
            if let ("STRICT", Some(refusal)) = (stringency, refusal) {
                assert_eq!(run.status, 3, "{text}: {}", run.stderr);
                assert!(run.stderr.contains("htsjdk.samtools.SAMFormatException: "));
                assert!(run.stderr.contains(refusal), "{text}: {}", run.stderr);
                continue;
            }
            assert_eq!(run.status, 0, "{text}: {}", run.stderr);
            let written = decompress_all(&std::fs::read(&output).unwrap()).unwrap();
            let expected = format!("{mended}@CO\tnew\n");
            assert_eq!(
                &written[8..8 + expected.len()],
                expected.as_bytes(),
                "{text}"
            );
            assert_eq!(written[8 + expected.len()..], binary, "{text}");
        }
    }

    // One empty block within a read is passed over; two in a row, or one where a read starts, are
    // the end of the file to htsjdk.
    let text = format!("{HD}{SQ}");
    let head = [b"BAM\x01", &(text.len() as u32).to_le_bytes()[..]].concat();
    let plain = [&head[..], text.as_bytes(), &binary].concat();
    let empty = compress(b"", 5).unwrap();
    let blocks = |cut: usize, empties: usize| {
        let whole = |part: &[u8]| {
            let bytes = compress(part, 5).unwrap();
            bytes[..bytes.len() - empty.len()].to_vec()
        };
        [
            whole(&plain[..cut]),
            empty.repeat(empties),
            whole(&plain[cut..]),
            empty.clone(),
        ]
        .concat()
    };
    let (path, out) = (input.to_str().unwrap(), output.to_str().unwrap());
    for (cut, empties, refusal) in [
        (20, 1, None),
        (
            20,
            2,
            Some("Premature EOF. Expected 43 but only received 12;"),
        ),
        (4, 1, Some("Premature EOF. Expected 4 but only received 0;")),
    ] {
        std::fs::write(&input, blocks(cut, empties)).unwrap();
        let run = gatk_cli::run(&args(&[
            "AddCommentsToBam",
            "-I",
            path,
            "-O",
            out,
            "-C",
            "new",
        ]));
        assert_eq!(
            run.status,
            if refusal.is_some() { 3 } else { 0 },
            "{}",
            run.stderr
        );
        assert!(
            run.stderr.contains(refusal.unwrap_or_default()),
            "{}",
            run.stderr
        );
    }
    std::fs::remove_dir_all(&dir).unwrap();
}
