//! `PairHMMNativeBinding.computeLikelihoods` for `RustPairHmm`.
//!
//! The Java side flattens `ReadDataHolder` and `HaplotypeDataHolder` into arrays of `byte[]`, so
//! nothing here reads a field by name. The answer is GKL's layout: read-major, `numHaplotypes`
//! likelihoods per read, `log10` of the probability.
//!
//! The kernel is the port of Java's `LoglessPairHMM`, in double precision for every pair, so these
//! are `LOGLESS_CACHING`'s bits on every CPU. GKL's AVX kernel computes in `float` first and redoes
//! a pair in `double` only when the float underflows, so its bits are not these.

use gatk_engine::pair_hmm::{reads_likelihoods_given_haplotype_log10, HmmRead};
use jni::objects::{JByteArray, JClass, JDoubleArray, JObjectArray};
use jni::{Env, EnvUnowned};

use crate::{guard, jni_error};

/// One read's five arrays, owned.
pub struct Read {
    pub bases: Vec<u8>,
    pub quals: Vec<u8>,
    pub insertion_quals: Vec<u8>,
    pub deletion_quals: Vec<u8>,
    pub gap_continuation: Vec<u8>,
}

/// Every read against every haplotype, read-major, as `computeLikelihoods` fills its array.
pub fn likelihoods(reads: &[Read], haplotypes: &[Vec<u8>]) -> Result<Vec<f64>, String> {
    for (index, read) in reads.iter().enumerate() {
        let n = read.bases.len();
        if [
            &read.quals,
            &read.insertion_quals,
            &read.deletion_quals,
            &read.gap_continuation,
        ]
        .iter()
        .any(|array| array.len() != n)
        {
            return Err(format!(
                "read {index}: its quality arrays are not as long as its bases"
            ));
        }
    }
    let views: Vec<HmmRead<'_>> = reads
        .iter()
        .map(|read| HmmRead {
            bases: &read.bases,
            quals: &read.quals,
            insertion_quals: &read.insertion_quals,
            deletion_quals: &read.deletion_quals,
            gap_continuation: &read.gap_continuation,
        })
        .collect();
    let mut out = vec![0.0; reads.len() * haplotypes.len()];
    let mut column = vec![0.0; reads.len()];
    for (h, haplotype) in haplotypes.iter().enumerate() {
        reads_likelihoods_given_haplotype_log10(haplotype, &views, &mut column);
        for (r, value) in column.iter().enumerate() {
            out[r * haplotypes.len() + h] = *value;
        }
    }
    Ok(out)
}

/// A Java `byte[][]`.
type ByteArrays<'local> = JObjectArray<'local, JByteArray<'local>>;

fn byte_arrays(env: &mut Env<'_>, arrays: &ByteArrays<'_>) -> Result<Vec<Vec<u8>>, String> {
    let n = arrays.len(env).map_err(jni_error)?;
    let mut out = Vec::with_capacity(n);
    for index in 0..n {
        let array = arrays.get_element(env, index).map_err(jni_error)?;
        out.push(env.convert_byte_array(&array).map_err(jni_error)?);
        env.delete_local_ref(array);
    }
    Ok(out)
}

#[no_mangle]
#[allow(clippy::too_many_arguments)]
pub extern "system" fn Java_io_github_ipnpbipn_gatkrs_RustPairHmm_computeLikelihoodsNative<
    'local,
>(
    mut env: EnvUnowned<'local>,
    _class: JClass<'local>,
    bases: ByteArrays<'local>,
    quals: ByteArrays<'local>,
    insertion_quals: ByteArrays<'local>,
    deletion_quals: ByteArrays<'local>,
    gap_continuation: ByteArrays<'local>,
    haplotypes: ByteArrays<'local>,
    out: JDoubleArray<'local>,
) {
    guard(&mut env, (), |env| {
        let columns = [
            byte_arrays(env, &bases)?,
            byte_arrays(env, &quals)?,
            byte_arrays(env, &insertion_quals)?,
            byte_arrays(env, &deletion_quals)?,
            byte_arrays(env, &gap_continuation)?,
        ];
        let [bases, quals, insertion_quals, deletion_quals, gap_continuation] = columns;
        let reads: Vec<Read> = bases
            .into_iter()
            .zip(quals)
            .zip(insertion_quals)
            .zip(deletion_quals)
            .zip(gap_continuation)
            .map(
                |((((bases, quals), insertion_quals), deletion_quals), gap_continuation)| Read {
                    bases,
                    quals,
                    insertion_quals,
                    deletion_quals,
                    gap_continuation,
                },
            )
            .collect();
        let haplotypes = byte_arrays(env, &haplotypes)?;
        let values = likelihoods(&reads, &haplotypes)?;
        let capacity = out.len(env).map_err(jni_error)?;
        if capacity < values.len() {
            return Err(format!(
                "likelihood array holds {capacity}, {} needed",
                values.len()
            ));
        }
        out.set_region(env, 0, &values).map_err(jni_error)
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use gatk_engine::pair_hmm::read_likelihood_given_haplotype_log10;

    #[test]
    fn the_layout_is_read_major_and_each_value_is_the_single_pair() {
        let read = |bases: &[u8]| Read {
            bases: bases.to_vec(),
            quals: vec![30; bases.len()],
            insertion_quals: vec![45; bases.len()],
            deletion_quals: vec![45; bases.len()],
            gap_continuation: vec![10; bases.len()],
        };
        let reads = [read(b"ACGTAC"), read(b"TTGCA")];
        let haplotypes = [
            b"GGACGTACGG".to_vec(),
            b"ATTGCATT".to_vec(),
            b"ACGT".to_vec(),
        ];
        let all = likelihoods(&reads, &haplotypes).unwrap();
        for (r, read) in reads.iter().enumerate() {
            for (h, haplotype) in haplotypes.iter().enumerate() {
                let single = read_likelihood_given_haplotype_log10(
                    haplotype,
                    &read.bases,
                    &read.quals,
                    &read.insertion_quals,
                    &read.deletion_quals,
                    &read.gap_continuation,
                );
                assert_eq!(all[r * 3 + h].to_bits(), single.to_bits());
            }
        }
    }
}
