//! BGZF blocks for `RustDeflater` and `RustInflater`: one raw deflate stream per call, which is how
//! htsjdk's `BlockCompressedOutputStream` and `BlockGunzipper` use a `Deflater` and an `Inflater`.
//!
//! Deflating is `gkl-deflate`'s `deflate_gkl`, which writes the bytes GKL's `IntelDeflater` writes on
//! an SSE4.2 CPU at every level, on any CPU. Inflating has one right answer, so it is `miniz_oxide`.

use jni::objects::{JByteArray, JClass};
use jni::sys::jint;
use jni::JNIEnv;

use crate::{guard, jni_error};

/// `java.util.zip.Deflater.DEFAULT_COMPRESSION`, which zlib reads as level 6.
const DEFAULT_COMPRESSION: i32 = -1;

/// The raw deflate stream of `data` at `level` (-1 to 9), as GKL writes it.
pub fn deflate(data: &[u8], level: i32) -> Result<Vec<u8>, String> {
    let level = match level {
        DEFAULT_COMPRESSION => 6,
        0..=9 => level as usize,
        other => return Err(format!("deflate level {other} is not -1 to 9")),
    };
    if level == 0 && data.len() > usize::from(u16::MAX) {
        return Err("level 0 is implemented for one stored block of at most 65,535 bytes".into());
    }
    Ok(gkl_deflate::deflate_gkl(data, level))
}

/// What a raw deflate stream inflates to, refusing more than `limit` bytes.
pub fn inflate(data: &[u8], limit: usize) -> Result<Vec<u8>, String> {
    miniz_oxide::inflate::decompress_to_vec_with_limit(data, limit)
        .map_err(|error| format!("invalid deflate stream: {:?}", error.status))
}

fn region(
    env: &mut JNIEnv<'_>,
    array: &JByteArray<'_>,
    offset: jint,
    length: jint,
) -> Result<Vec<u8>, String> {
    let size = env.get_array_length(array).map_err(jni_error)?;
    if offset < 0 || length < 0 || offset.checked_add(length).is_none_or(|end| end > size) {
        return Err(format!(
            "region {offset}+{length} outside an array of {size}"
        ));
    }
    let mut buffer = vec![0i8; length as usize];
    env.get_byte_array_region(array, offset, &mut buffer)
        .map_err(jni_error)?;
    Ok(buffer.into_iter().map(|b| b as u8).collect())
}

fn put(
    env: &mut JNIEnv<'_>,
    array: &JByteArray<'_>,
    offset: jint,
    capacity: jint,
    bytes: &[u8],
) -> Result<jint, String> {
    let size = env.get_array_length(array).map_err(jni_error)?;
    if offset < 0 || capacity < 0 || offset.checked_add(capacity).is_none_or(|end| end > size) {
        return Err(format!(
            "region {offset}+{capacity} outside an array of {size}"
        ));
    }
    // Did not fit: the caller sees nothing written and `finished()` false, as with GKL.
    if bytes.len() > capacity as usize {
        return Ok(-1);
    }
    let signed: Vec<i8> = bytes.iter().map(|&b| b as i8).collect();
    env.set_byte_array_region(array, offset, &signed)
        .map_err(jni_error)?;
    Ok(bytes.len() as jint)
}

/// Compresses `input[in_offset..][..in_length]` into `output[out_offset..][..out_capacity]`;
/// returns the compressed length, or -1 when it does not fit.
#[no_mangle]
#[allow(clippy::too_many_arguments)]
pub extern "system" fn Java_io_github_ipnpbipn_gatkrs_RustDeflater_deflateNative<'local>(
    mut env: JNIEnv<'local>,
    _class: JClass<'local>,
    input: JByteArray<'local>,
    in_offset: jint,
    in_length: jint,
    level: jint,
    output: JByteArray<'local>,
    out_offset: jint,
    out_capacity: jint,
) -> jint {
    guard(&mut env, -1, |env| {
        let data = region(env, &input, in_offset, in_length)?;
        let compressed = deflate(&data, level)?;
        put(env, &output, out_offset, out_capacity, &compressed)
    })
}

/// Inflates `input[in_offset..][..in_length]` into `output[out_offset..][..out_capacity]`; returns
/// the inflated length, or -1 when it does not fit.
#[no_mangle]
#[allow(clippy::too_many_arguments)]
pub extern "system" fn Java_io_github_ipnpbipn_gatkrs_RustInflater_inflateNative<'local>(
    mut env: JNIEnv<'local>,
    _class: JClass<'local>,
    input: JByteArray<'local>,
    in_offset: jint,
    in_length: jint,
    output: JByteArray<'local>,
    out_offset: jint,
    out_capacity: jint,
) -> jint {
    guard(&mut env, -1, |env| {
        let data = region(env, &input, in_offset, in_length)?;
        let inflated = inflate(&data, out_capacity.max(0) as usize + 1)?;
        put(env, &output, out_offset, out_capacity, &inflated)
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn every_level_round_trips() {
        let data: Vec<u8> = (0..20_000u32)
            .map(|i| b"ACGTN"[(i * i % 7 % 5) as usize])
            .collect();
        for level in -1..=9 {
            let compressed = deflate(&data, level).unwrap();
            assert_eq!(
                inflate(&compressed, data.len()).unwrap(),
                data,
                "level {level}"
            );
        }
    }

    #[test]
    fn a_corrupt_stream_is_an_error() {
        assert!(inflate(&[0xff, 0xff, 0xff], 100).is_err());
    }
}
