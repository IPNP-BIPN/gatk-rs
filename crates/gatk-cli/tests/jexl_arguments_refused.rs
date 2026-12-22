//! The refusals of `VariantFiltration.onTraversalStart` and of the expressions SelectVariants and
//! VariantFiltration compile before they read a record. Measured in GATK 4.7.0.0.

const VCF: &str = "##fileformat=VCFv4.2
##INFO=<ID=DP,Number=1,Type=Integer,Description=\"depth\">
##contig=<ID=chr1,length=1000>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO
chr1\t100\t.\tA\tC\t60\tPASS\tDP=9
";

#[test]
fn a_run_is_refused_before_its_first_record() {
    let dir = std::env::temp_dir().join(format!("gatk-cli-jexl-refused-{}", std::process::id()));
    std::fs::create_dir_all(&dir).expect("a scratch directory");
    let input = dir.join("in.vcf").display().to_string();
    let output = dir.join("out.vcf").display().to_string();
    std::fs::write(&input, VCF).expect("the input");
    let uneven = "Inconsistent number of provided filter names and expressions: ";
    let unparsed = "Invalid expression used (DP>>3). Please see the JEXL docs for correct syntax.";
    let no_mask = "has a bad value: argument not allowed if mask argument is not provided";
    let cases = [
        (
            "VariantFiltration --filter-expression QUAL>50.0",
            3,
            format!("{uneven}names=[] exps=[QUAL>50.0]"),
        ),
        (
            "VariantFiltration --filter-name A",
            3,
            format!("{uneven}names=[A] exps=[]"),
        ),
        (
            "VariantFiltration --genotype-filter-name G",
            3,
            format!("{uneven}names=[G] exps=[]"),
        ),
        (
            "VariantFiltration --filter-name A --filter-expression DP>>3",
            3,
            format!("Argument Ahas a bad value. {unparsed}"),
        ),
        (
            "VariantFiltration --cluster-size 1",
            1,
            "Argument cluster-size has a bad value: values lower than 2 are not allowed".into(),
        ),
        (
            "VariantFiltration --mask-extension -1",
            1,
            "Argument mask-extension has a bad value: negative values are not allowed".into(),
        ),
        (
            "VariantFiltration --filter-not-in-mask",
            1,
            format!("Argument filter-not-in-mask {no_mask}"),
        ),
        (
            "VariantFiltration --mask-description d",
            1,
            format!("Argument mask-description {no_mask}"),
        ),
        // The first expression keeps the only record, so the second is never evaluated.
        (
            "SelectVariants -select QUAL>50.0 -select DP>>3",
            3,
            format!("Argument select-1has a bad value. {unparsed}"),
        ),
    ];
    for (line, status, message) in cases {
        let mut args: Vec<String> = line.split(' ').map(str::to_string).collect();
        args.extend(["-V", &input, "-O", &output].map(str::to_string));
        let ran = gatk_cli::run(&args);
        assert_eq!(ran.status, status, "{line}: {}", ran.stderr);
        assert!(ran.stderr.contains(&message), "{line}: {}", ran.stderr);
    }
    let _ = std::fs::remove_dir_all(&dir);
}
