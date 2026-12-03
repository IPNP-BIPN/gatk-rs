//! `gatk <Tool> <args>`.
//!
//! `mainEntry` ends in `System.exit`, and so does this: the status is the whole of what a caller
//! downstream of it can see.

use std::io::Write;

// mimalloc: on chr20 MarkDuplicatesSpark at local[4], 17% fewer instructions and 16% less peak RSS
// than the system allocator.
#[cfg(feature = "mimalloc")]
#[global_allocator]
static ALLOCATOR: mimalloc::MiMalloc = mimalloc::MiMalloc;

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let outcome = gatk_cli::run(&args);
    print!("{}", outcome.stdout);
    let _ = std::io::stdout().flush();
    eprint!("{}", outcome.stderr);
    let _ = std::io::stderr().flush();
    std::process::exit(outcome.status);
}
