//! Fulcrum Genomics' PairHMM (`fgkl-pairhmm`, MIT, pure Rust): the kernel
//! `--pair-hmm-implementation FASTEST_AVAILABLE` (the default) runs. `LOGLESS_CACHING` (the
//! Java-order kernel) and `AVX_LOGLESS_CACHING` (GKL's) stay selectable by name.
//!
//! By default it runs in double precision on the widest backend the CPU has, chosen at run time:
//! AVX-512, then AVX2, then NEON, then scalar. It is not bit-identical to `LoglessPairHMM`: on the
//! goldens, the 4 Mb GIAB window and full chr20 it gave the same records and GIAB metrics. On
//! another full chr20 it moved 16 Mutect2 records (`ECNTH` mostly, two FILTERs) and one GVCF record,
//! where ties of the Java order are broken here (docs/fgkl-and-lorikeet.md).
//!
//! `GATK_RS_FGKL_PAIRHMM=<backend>-<precision>` picks another configuration. `<backend>` is
//! `widest`, `scalar`, `neon`, `avx2` or `avx512`; `<precision>` is `double` or `float`. **Float**
//! (GKL's policy: f32, f64 for pairs that underflow) is a little faster but moves QUAL, PL and AD
//! at some sites, and Mutect2's `ECNTH` and so FilterMutectCalls' `clustered_events`.

use crate::pair_hmm::HmmRead;
use fgkl_pairhmm::{Backend, Config, PairHmm, Precision, ReadRef};
use std::sync::LazyLock;

/// The kernel `GATK_RS_FGKL_PAIRHMM` names, or `widest-double` when it is unset.
///
/// # Panics
///
/// On a value it cannot parse, or a backend this CPU lacks: a misspelt setting would silently
/// run another kernel.
pub fn kernel() -> &'static PairHmm {
    static KERNEL: LazyLock<PairHmm> = LazyLock::new(|| {
        let value = std::env::var("GATK_RS_FGKL_PAIRHMM")
            .ok()
            .filter(|v| !v.is_empty())
            .unwrap_or_else(|| "widest-double".to_string());
        parse(&value).unwrap_or_else(|e| panic!("GATK_RS_FGKL_PAIRHMM={value}: {e}"))
    });
    &KERNEL
}

fn parse(value: &str) -> Result<PairHmm, String> {
    let (backend, precision) = value
        .split_once('-')
        .ok_or("expected <widest|scalar|neon|avx2|avx512>-<float|double>")?;
    let config = Config {
        precision: precision.parse::<Precision>()?,
        backend: match backend {
            "widest" => None,
            name => Some(name.parse::<Backend>()?),
        },
        ..Config::default()
    };
    PairHmm::new(&config).map_err(|e| e.to_string())
}

/// Every read against every haplotype into `out[h][r]`; `false`, with `out` untouched, where fgkl
/// refuses the input (an empty read), so the caller can run the Java kernel instead.
pub fn reads_likelihoods_given_haplotypes_log10(
    kernel: &PairHmm,
    haplotypes: &[&[u8]],
    reads: &[HmmRead<'_>],
    out: &mut [Vec<f64>],
) -> bool {
    let refs: Vec<ReadRef<'_>> = reads
        .iter()
        .map(|r| ReadRef {
            bases: r.bases,
            quals: r.quals,
            ins_gop: r.insertion_quals,
            del_gop: r.deletion_quals,
            gcp: r.gap_continuation,
        })
        .collect();
    let mut flat = vec![0.0; refs.len() * haplotypes.len()];
    if kernel
        .compute_log10_likelihoods(&refs, haplotypes, &mut flat)
        .is_err()
    {
        return false;
    }
    for (r, row) in flat.chunks(haplotypes.len().max(1)).enumerate() {
        for (h, &value) in row.iter().enumerate() {
            out[h][r] = value;
        }
    }
    true
}

#[cfg(test)]
mod tests {
    #[test]
    fn parses_the_documented_settings_and_refuses_others() {
        assert!(super::parse("widest-float").is_ok());
        assert!(super::parse("widest-double").is_ok());
        assert!(super::parse("scalar-double").is_ok());
        assert!(super::parse("widest").is_err());
        assert!(super::parse("scalar-half").is_err());
        assert!(super::parse("sse-float").is_err());
    }
}
