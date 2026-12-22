//! `SWAlignerNativeBinding.align` for `RustSmithWaterman`: the CIGAR as text, the offset through a
//! one-element array, as `SWNativeAlignerResult` carries them.

use gatk_engine::smith_waterman::{
    SmithWatermanAligner, SmithWatermanJavaAligner, SwOverhangStrategy, SwParameters,
};
use jni::objects::{JByteArray, JClass, JIntArray};
use jni::sys::{jint, jstring};
use jni::EnvUnowned;

use crate::{guard, jni_error};

/// `SWOverhangStrategy` by ordinal, in the enum's declaration order.
fn strategy(ordinal: jint) -> Result<SwOverhangStrategy, String> {
    Ok(match ordinal {
        0 => SwOverhangStrategy::SoftClip,
        1 => SwOverhangStrategy::Indel,
        2 => SwOverhangStrategy::LeadingIndel,
        3 => SwOverhangStrategy::Ignore,
        other => return Err(format!("unknown SWOverhangStrategy ordinal {other}")),
    })
}

/// The alignment as `(cigar, offset)`, what the export returns, callable without a JVM.
pub fn align(
    reference: &[u8],
    alternate: &[u8],
    parameters: SwParameters,
    strategy_ordinal: i32,
) -> Result<(String, i32), String> {
    let alignment = SmithWatermanJavaAligner
        .align(
            reference,
            alternate,
            &parameters,
            strategy(strategy_ordinal)?,
        )
        .map_err(|error| format!("{error:?}"))?;
    Ok((alignment.cigar.to_text(), alignment.alignment_offset))
}

#[no_mangle]
#[allow(clippy::too_many_arguments)]
pub extern "system" fn Java_io_github_ipnpbipn_gatkrs_RustSmithWaterman_alignNative<'local>(
    mut env: EnvUnowned<'local>,
    _class: JClass<'local>,
    reference: JByteArray<'local>,
    alternate: JByteArray<'local>,
    match_value: jint,
    mismatch_penalty: jint,
    gap_open_penalty: jint,
    gap_extend_penalty: jint,
    overhang_strategy: jint,
    offset: JIntArray<'local>,
) -> jstring {
    guard(&mut env, std::ptr::null_mut(), |env| {
        let reference = env.convert_byte_array(&reference).map_err(jni_error)?;
        let alternate = env.convert_byte_array(&alternate).map_err(jni_error)?;
        let parameters = SwParameters::new(
            match_value,
            mismatch_penalty,
            gap_open_penalty,
            gap_extend_penalty,
        );
        let (cigar, alignment_offset) =
            align(&reference, &alternate, parameters, overhang_strategy)?;
        offset
            .set_region(env, 0, &[alignment_offset])
            .map_err(jni_error)?;
        Ok(env.new_string(cigar).map_err(jni_error)?.into_raw())
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_read_inside_the_reference_is_found_where_it_is() {
        // SOFTCLIP takes the exact-match path SWNativeAlignerWrapper also takes.
        let (cigar, offset) = align(
            b"AAACCCGGGTTT",
            b"CCCGGG",
            SwParameters::new(200, -150, -260, -11),
            0,
        )
        .unwrap();
        assert_eq!((cigar.as_str(), offset), ("6M", 3));
    }

    #[test]
    fn an_unknown_strategy_is_an_error_not_a_panic() {
        assert!(align(b"A", b"A", SwParameters::new(1, -1, -1, -1), 9).is_err());
    }
}
