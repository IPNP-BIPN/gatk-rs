//! `gatk <Tool> <args>`.
//!
//! `mainEntry` ends in `System.exit`, and so does this: the status is the whole of what a caller
//! downstream of it can see. The launcher script's own options are taken out first
//! ([`gatk_cli::wrapper`]), as GATK's `gatk` script takes them out before `java` starts.

use std::io::Write;

// mimalloc: on chr20 MarkDuplicatesSpark at local[4], 17% fewer instructions and 16% less peak RSS
// than the system allocator.
#[cfg(feature = "mimalloc")]
#[global_allocator]
static ALLOCATOR: mimalloc::MiMalloc = mimalloc::MiMalloc;

fn main() {
    let launch = match gatk_cli::wrapper::launch(std::env::args().skip(1).collect()) {
        Ok(launch) => launch,
        Err(message) => {
            eprintln!("{message}");
            std::process::exit(gatk_cli::wrapper::LAUNCH_EXCEPTION_EXIT_VALUE);
        }
    };
    for note in &launch.notes {
        eprintln!("{note}");
    }
    if launch.dry_run {
        println!("gatk {}", launch.args.join(" "));
        return;
    }
    let outcome = gatk_cli::run(&launch.args);
    print!("{}", outcome.stdout);
    let _ = std::io::stdout().flush();
    eprint!("{}", outcome.stderr);
    let _ = std::io::stderr().flush();
    std::process::exit(outcome.status);
}
