//! What the reference throws from where the port has no refusal to return: an access Java itself
//! checks, such as a quality asked of a read that has none.
//!
//! It unwinds as there, up to `Main`: `gatk_tools::main_entry::Thrown::catch` takes it.

/// An exception on its way up.
pub struct JavaException {
    pub class: &'static str,
    pub message: String,
}

/// Throws it. Nothing is printed on the way, as a panic would.
#[cold]
pub fn throw(class: &'static str, message: String) -> ! {
    std::panic::resume_unwind(Box::new(JavaException { class, message }))
}

/// `array[index]`.
#[inline]
pub fn at(array: &[u8], index: i32) -> u8 {
    match array.get(index as usize) {
        Some(value) => *value,
        None => out_of_bounds(index, array.len()),
    }
}

#[cold]
fn out_of_bounds(index: i32, length: usize) -> ! {
    throw(
        "java.lang.ArrayIndexOutOfBoundsException",
        format!("Index {index} out of bounds for length {length}"),
    )
}
