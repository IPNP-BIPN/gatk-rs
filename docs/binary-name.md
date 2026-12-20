# The binary is not called `gatk`

**Status: proposal.** The name below works as it stands; the maintainer chooses the final one. Changing it is one line in `crates/gatk-cli/Cargo.toml` plus the paths this change touched.

## Why

Until this change the port built a binary called `gatk`. On a `PATH`, in a Docker image or in a
WDL task, that name says "this is GATK". It is not: it is an unofficial port, not affiliated with
or endorsed by the Broad Institute (NOTICE). A user who installs it should never end up running it
in place of GATK without having asked for that, and GATK's maintainers should never have to field a
bug report about a binary that only looked like theirs.

## What changed

- `cargo build -p gatk-cli` builds `gatk-rs`. The command line it takes is unchanged: GATK's own
  tool names and arguments, so `gatk-rs HaplotypeCaller ...` is `gatk HaplotypeCaller ...`.
- Running it as `gatk` is an explicit opt-in, in three forms:
  - a symlink, `ln -s gatk-rs gatk`, which the release archive's install notes show and nothing
    creates for you;
  - `docker build --build-arg GATK_ALIAS=1`, for a WDL task that calls `gatk` by name;
  - the `gatk-rs-as-gatk` subpackage of the Bioconda recipe in `packaging/bioconda`, which
    refuses to install beside `gatk4`.
- Every script, workflow and document that named `target/*/gatk` now names `target/*/gatk-rs`.

## Candidate names

| name | for | against |
|---|---|---|
| `gatk-rs` (current) | matches the repository and crate names; obvious to a GATK user | still contains the GATK name, which the Broad owns |
| a name without "gatk" | no possible confusion with, or claim on, the Broad's name | a GATK user has to be told what it is |

Whatever the final name, it should not borrow GATK's more than it needs to.
