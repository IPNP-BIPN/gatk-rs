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
