//! The kernels GATK loads as native code, as one JNI library for the JVM GATK already is.
//!
//! GATK reaches native code in five places, and each has a Java interface it can swap:
//!
//! | kernel | Java seam | what this library answers |
//! |---|---|---|
//! | PairHMM | `PairHMMNativeBinding` (gatk-native-bindings) | [`pair_hmm`] |
//! | Smith-Waterman | `SWAlignerNativeBinding` (gatk-native-bindings) | [`smith_waterman`] |
//! | BGZF deflate and inflate | htsjdk's `DeflaterFactory` and `InflaterFactory` | [`compression`] |
//! | BWA-MEM | `BwaMemIndex`'s own JNI symbols, loaded from `LIBBWA_PATH` | [`bwa`] |
//! | fermi-lite | `FermiLiteAssembler`'s own JNI symbols, loaded from `LIBFML_PATH` | [`fermi_lite`] |
//!
//! The first three are called through the small Java classes of `java/` (the `gatk-rs-native` jar),
//! which implement GKL's interfaces, so GATK needs one more enum value per kernel and nothing else.
//! The last two export exactly the symbols of `libbwa` and `libfml` with the same buffer layouts,
//! because both JNI jars already load whatever library the property names: every caller, Spark
//! executors included, switches without a line of GATK changing in between.
//!
//! Every export runs inside [`guard`]: a Rust panic becomes a Java exception, never an abort of the
//! JVM, which on a Spark executor would take every task on it down.

pub mod bwa;
pub mod compression;
pub mod fermi_lite;
pub mod pair_hmm;
pub mod smith_waterman;

use std::panic::{catch_unwind, AssertUnwindSafe};

use jni::strings::JNIString;
use jni::{jni_str, Env, EnvUnowned, Outcome};

/// Runs `body`, and turns an `Err` or a panic into a pending `java.lang.IllegalStateException`
/// whose message says what went wrong; the JVM sees `fallback` as the return value, which it ignores
/// because an exception is pending. A Java exception already pending (a JNI call that failed) is
/// left as it is.
pub(crate) fn guard<'local, T: Copy>(
    env: &mut EnvUnowned<'local>,
    fallback: T,
    body: impl FnOnce(&mut Env<'local>) -> Result<T, String>,
) -> T {
    let outcome = env.with_env(|env| -> jni::errors::Result<T> {
        let message = match catch_unwind(AssertUnwindSafe(|| body(env))) {
            Ok(Ok(value)) => return Ok(value),
            Ok(Err(message)) => message,
            Err(payload) => {
                let what = payload
                    .downcast_ref::<&str>()
                    .map(|s| s.to_string())
                    .or_else(|| payload.downcast_ref::<String>().cloned())
                    .unwrap_or_else(|| "unknown panic".to_string());
                format!("gatk-native panicked: {what}")
            }
        };
        if !env.exception_check() {
            env.throw_new(
                jni_str!("java/lang/IllegalStateException"),
                JNIString::from(message),
            )?;
        }
        Ok(fallback)
    });
    match outcome.into_outcome() {
        Outcome::Ok(value) => value,
        _ => fallback,
    }
}

/// A `jni` error as the text of the exception [`guard`] throws.
pub(crate) fn jni_error(error: jni::errors::Error) -> String {
    format!("JNI: {error}")
}
