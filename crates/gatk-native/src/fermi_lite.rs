//! `libfml`'s four JNI functions, symbol for symbol, so that `FermiLiteAssembler` loads this library
//! when `LIBFML_PATH` names it. The buffers are the ones `FermiLiteAssembler.java` and
//! `org_broadinstitute_hellbender_utils_fermi_FermiLiteAssembler.c` (gatk-fermilite-jni 1.2.0)
//! exchange.
//!
//! The assembler is `gatk-fermilite`, the port of the commit GATK bundles, which supports what GATK
//! sets: the cleaning flag, with one thread. Any other option that differs from `fml_opt_init` is
//! refused with an exception rather than silently ignored. Where the C library would hit an
//! `assert` and abort the JVM, this throws.

use gatk_fermilite::{assemble_read_data, Contig, FmlOpt};
use jni::objects::{JByteBuffer, JClass};
use jni::sys::{jobject, jstring};
use jni::{Env, EnvUnowned};

use crate::{guard, jni_error};

/// `sizeof(fml_opt_t)`: six `int`s, then `magopt_t`'s eleven `int`s and three `float`s.
pub const FML_OPT_SIZE: usize = 80;

/// `fml_opt_init` as the bytes of an `fml_opt_t`, in the order of its fields.
pub fn default_options() -> [u8; FML_OPT_SIZE] {
    let ints: [i32; 17] = [
        1,
        0,
        4,
        8,
        33,
        0, // n_threads, ec_k, min_cnt, max_cnt, min_asm_ovlp, min_merge_len
        gatk_fermilite::MAG_F_NO_SIMPL | gatk_fermilite::MAG_F_POPOPEN, // flag
        0,
        300,
        4,
        3,
        512,
        50,
        64,
        0,
        0,
        6, // min_ovlp .. min_merge_len, trim_len, trim_depth
    ];
    let floats: [f32; 3] = [0.7, 10.0, 0.15];
    let mut out = [0u8; FML_OPT_SIZE];
    for (i, v) in ints.iter().enumerate() {
        out[i * 4..i * 4 + 4].copy_from_slice(&v.to_ne_bytes());
    }
    for (i, v) in floats.iter().enumerate() {
        out[68 + i * 4..72 + i * 4].copy_from_slice(&v.to_ne_bytes());
    }
    out
}

/// The options `opts` holds, if the port supports them: everything as `fml_opt_init` leaves it but
/// the cleaning flag (offset 24).
pub fn options(opts: &[u8]) -> Result<FmlOpt, String> {
    if opts.len() != FML_OPT_SIZE {
        return Err(format!(
            "fml_opt_t is {FML_OPT_SIZE} bytes, got {}",
            opts.len()
        ));
    }
    let defaults = default_options();
    const NAMES: [&str; 20] = [
        "n_threads",
        "ec_k",
        "min_cnt",
        "max_cnt",
        "min_asm_ovlp",
        "min_merge_len",
        "flag",
        "min_ovlp",
        "min_elen",
        "min_ensr",
        "min_insr",
        "max_bdist",
        "max_bdiff",
        "max_bvtx",
        "mag min_merge_len",
        "trim_len",
        "trim_depth",
        "min_dratio1",
        "max_bcov",
        "max_bfrac",
    ];
    for (field, name) in NAMES.iter().enumerate() {
        let at = field * 4;
        if field != 6 && opts[at..at + 4] != defaults[at..at + 4] {
            return Err(format!(
                "fermi-lite option {name} is not supported by the Rust port unless left at its default"
            ));
        }
    }
    let flag = i32::from_ne_bytes(opts[24..28].try_into().expect("four bytes"));
    Ok(FmlOpt::default().with_cleaning_flag(flag))
}

/// The buffer `interpretAssemblyData` reads: the contig count, the byte pool's offset, then per
/// contig its length, supporting reads, connection count and `fml_ovlp_t`s, then the pool of each
/// contig's sequence and coverage.
pub fn assembly_data(contigs: &[Contig]) -> Vec<u8> {
    let mut ints: Vec<i32> = vec![contigs.len() as i32, 0];
    for contig in contigs {
        ints.extend([
            contig.seq.len() as i32,
            contig.nsr,
            contig.ovlp.len() as i32,
        ]);
        for overlap in &contig.ovlp {
            ints.extend([overlap.raw_len, overlap.raw_id]);
        }
    }
    ints[1] = (ints.len() * 4) as i32;
    let mut out: Vec<u8> = ints.iter().flat_map(|v| v.to_ne_bytes()).collect();
    for contig in contigs {
        out.extend_from_slice(&contig.seq);
        out.extend_from_slice(&contig.cov);
    }
    out
}

/// Memory for a direct `ByteBuffer` that `destroyByteBuffer` frees: its length sits in the eight
/// bytes before what Java sees, as `free` would know it in C.
pub(crate) fn leak_buffer(bytes: &[u8]) -> (*mut u8, usize) {
    let words = bytes.len().div_ceil(8) + 1;
    let mut block = vec![0u64; words].into_boxed_slice();
    block[0] = bytes.len() as u64;
    let base = Box::into_raw(block) as *mut u64;
    // SAFETY: `base` owns `words` u64s, the first being the header.
    let data = unsafe { base.add(1) as *mut u8 };
    unsafe { std::ptr::copy_nonoverlapping(bytes.as_ptr(), data, bytes.len()) };
    (data, bytes.len())
}

/// Frees what [`leak_buffer`] returned.
///
/// # Safety
///
/// `data` came from [`leak_buffer`] and is not used again.
pub(crate) unsafe fn free_buffer(data: *mut u8) {
    let base = (data as *mut u64).sub(1);
    let len = *base as usize;
    let words = len.div_ceil(8) + 1;
    drop(Box::from_raw(std::ptr::slice_from_raw_parts_mut(
        base, words,
    )));
}

pub(crate) fn new_direct_buffer(env: &mut Env<'_>, bytes: &[u8]) -> Result<jobject, String> {
    let (data, len) = leak_buffer(bytes);
    // SAFETY: `data` is `len` bytes that live until `destroyByteBuffer`.
    match unsafe { env.new_direct_byte_buffer(data, len) } {
        Ok(buffer) => Ok(buffer.into_raw()),
        Err(error) => {
            unsafe { free_buffer(data) };
            Err(jni_error(error))
        }
    }
}

pub(crate) fn direct_bytes<'a>(
    env: &mut Env<'_>,
    buffer: &'a JByteBuffer<'_>,
) -> Result<&'a [u8], String> {
    let address = env.get_direct_buffer_address(buffer).map_err(jni_error)?;
    let capacity = env.get_direct_buffer_capacity(buffer).map_err(jni_error)?;
    // SAFETY: a direct buffer's address and capacity, which the Java caller keeps alive for the call.
    Ok(unsafe { std::slice::from_raw_parts(address, capacity) })
}

#[no_mangle]
pub extern "system" fn Java_org_broadinstitute_hellbender_utils_fermi_FermiLiteAssembler_createDefaultOptions<
    'local,
>(
    mut env: EnvUnowned<'local>,
    _class: JClass<'local>,
) -> jobject {
    guard(&mut env, std::ptr::null_mut(), |env| {
        new_direct_buffer(env, &default_options())
    })
}

#[no_mangle]
pub extern "system" fn Java_org_broadinstitute_hellbender_utils_fermi_FermiLiteAssembler_createAssemblyData<
    'local,
>(
    mut env: EnvUnowned<'local>,
    _class: JClass<'local>,
    opts: JByteBuffer<'local>,
    reads: JByteBuffer<'local>,
) -> jobject {
    guard(&mut env, std::ptr::null_mut(), |env| {
        let options = options(direct_bytes(env, &opts)?)?;
        let contigs = assemble_read_data(&options, direct_bytes(env, &reads)?)
            .map_err(|error| error.to_string())?;
        new_direct_buffer(env, &assembly_data(&contigs))
    })
}

#[no_mangle]
pub extern "system" fn Java_org_broadinstitute_hellbender_utils_fermi_FermiLiteAssembler_destroyByteBuffer<
    'local,
>(
    mut env: EnvUnowned<'local>,
    _class: JClass<'local>,
    buffer: JByteBuffer<'local>,
) {
    guard(&mut env, (), |env| {
        let address = env.get_direct_buffer_address(&buffer).map_err(jni_error)?;
        // SAFETY: every buffer handed to Java here came from `new_direct_buffer`.
        unsafe { free_buffer(address) };
        Ok(())
    })
}

#[no_mangle]
pub extern "system" fn Java_org_broadinstitute_hellbender_utils_fermi_FermiLiteAssembler_getVersion<
    'local,
>(
    mut env: EnvUnowned<'local>,
    _class: JClass<'local>,
) -> jstring {
    guard(&mut env, std::ptr::null_mut(), |env| {
        // The C library's commit, marked so that GATK can tell which library answered.
        let version = format!("{} (gatk-native)", gatk_fermilite::FML_COMMIT);
        Ok(env.new_string(version).map_err(jni_error)?.into_raw())
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_default_options_are_the_ports_default() {
        let opt = options(&default_options()).unwrap();
        assert_eq!(opt.cleaning_flag(), FmlOpt::default().cleaning_flag());
    }

    #[test]
    fn a_changed_option_other_than_the_flag_is_refused() {
        let mut bytes = default_options();
        bytes[0..4].copy_from_slice(&4i32.to_ne_bytes()); // n_threads
        assert!(options(&bytes).unwrap_err().contains("n_threads"));
        let mut bytes = default_options();
        bytes[24..28].copy_from_slice(&0x60i32.to_ne_bytes());
        assert_eq!(options(&bytes).unwrap().cleaning_flag(), 0x60);
    }

    #[test]
    fn a_buffer_survives_its_round_trip() {
        let (data, len) = leak_buffer(b"twelve bytes");
        assert_eq!(
            unsafe { std::slice::from_raw_parts(data, len) },
            b"twelve bytes"
        );
        unsafe { free_buffer(data) };
    }
}
