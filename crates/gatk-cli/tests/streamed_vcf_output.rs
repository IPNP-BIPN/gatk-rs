//! What a VCF written as its records come has in common with one written whole: a `.bcf` output is
//! BCF, and an empty element of an INFO list is `.` (decision 0056).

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
