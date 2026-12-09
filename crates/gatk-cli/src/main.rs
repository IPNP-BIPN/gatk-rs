//! `gatk-rs <Tool> <args>`, which takes GATK's own command line.
//!
//! `mainEntry` ends in `System.exit`, and so does this: the status is the whole of what a caller
//! downstream of it can see.

use std::io::Write;

#[cfg(feature = "mimalloc")]
#[global_allocator]
static ALLOCATOR: mimalloc::MiMalloc = mimalloc::MiMalloc;

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let outcome = gatk_cli::run(&args);
    if std::env::var_os("GATK_RS_PAIRHMM_TIMING").is_some() {
        eprint!("{}", gatk_engine::pairhmm_bench::report());
    }
    print!("{}", outcome.stdout);
    let _ = std::io::stdout().flush();
    eprint!("{}", outcome.stderr);
    let _ = std::io::stderr().flush();
    std::process::exit(outcome.status);
}
