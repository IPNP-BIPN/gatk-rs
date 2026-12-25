//! What the reference throws from where the port has no refusal to return: an access Java itself
//! checks, such as a quality asked of a read that has none.
//!
//! It unwinds as there, up to `Main`: `gatk_tools::main_entry::Thrown::catch` takes it.

/// A capability the reference has and this port does not, which is no exception of the reference's
/// at all. The name is deliberately not a Java one: `::` cannot appear in a binary class name, so
/// a reader and a diff both see at once that this line is the port's and not GATK's.
pub const PORT_LIMITATION: &str = "gatk_rs::PortLimitation";

/// The port's own plumbing failing where no golden says what the reference does, which is a third
/// thing again: not a refusal, and not a feature that was never carried.
pub const PORT_FAILURE: &str = "gatk_rs::PortFailure";

/// An exception on its way up.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct JavaException {
    pub class: &'static str,
    /// `None` where Java's is null.
    pub message: Option<String>,
}

impl JavaException {
    /// Throws it. Nothing is printed on the way, as a panic would.
    #[cold]
    pub fn throw(self) -> ! {
        std::panic::resume_unwind(Box::new(self))
    }
}

/// [`JavaException::throw`].
#[cold]
pub fn throw(class: &'static str, message: String) -> ! {
    JavaException {
        class,
        message: Some(message),
    }
    .throw()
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
