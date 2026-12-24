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
        None => out_of_bounds(
            "java.lang.ArrayIndexOutOfBoundsException",
            index,
            array.len(),
        ),
    }
}

/// `list.get(index)`, an `ArrayList`'s.
pub fn get(list: &[u8], index: i32) -> u8 {
    match list.get(index as usize) {
        Some(value) => *value,
        None => out_of_bounds("java.lang.IndexOutOfBoundsException", index, list.len()),
    }
}

#[cold]
fn out_of_bounds(class: &'static str, index: i32, length: usize) -> ! {
    throw(
        class,
        format!("Index {index} out of bounds for length {length}"),
    )
}
