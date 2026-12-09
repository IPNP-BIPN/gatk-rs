#!/usr/bin/env python3
"""Add one feature per candidate allocator to a gatk-rs or picard-rs checkout (bench only).

    alloc_patch.py gatk <root>     # crates/gatk-cli: main.rs + Cargo.toml
    alloc_patch.py picard <root>   # crates/picard-analysis: lib.rs + Cargo.toml

Features: alloc-mi (mimalloc), alloc-sys (System), alloc-talc, alloc-rusty, alloc-numa, alloc-dl.
Build with --no-default-features is not needed: exactly one alloc-* feature is passed per build.
"""
import pathlib
import re
import sys

DEPS = '''
talc = { version = "=5.2.0", optional = true }
spinning_top = { version = "0.3", optional = true }
rusty_alloc-api = { version = "=2.7.0", optional = true }
numalloc = { version = "=0.1.3", optional = true }
dlmalloc = { version = "=0.2.14", optional = true, features = ["global"] }
'''
FEATURES = '''alloc-sys = []
alloc-talc = ["dep:talc", "dep:spinning_top"]
alloc-rusty = ["dep:rusty_alloc-api"]
alloc-numa = ["dep:numalloc"]
alloc-dl = ["dep:dlmalloc"]
'''
STATICS = '''
#[cfg(feature = "alloc-talc")]
#[global_allocator]
static BENCH_ALLOC: talc::TalcLock<spinning_top::RawSpinlock, talc::source::GlobalAllocSource<std::alloc::System>> =
    talc::TalcLock::new(talc::source::GlobalAllocSource::new(std::alloc::System));
#[cfg(feature = "alloc-rusty")]
#[global_allocator]
static BENCH_ALLOC: rusty_alloc_api::RustyAlloc = rusty_alloc_api::RustyAlloc;
#[cfg(feature = "alloc-numa")]
#[global_allocator]
static BENCH_ALLOC: numalloc::NumaAlloc = numalloc::NumaAlloc::new();
#[cfg(feature = "alloc-dl")]
#[global_allocator]
static BENCH_ALLOC: dlmalloc::GlobalDlmalloc = dlmalloc::GlobalDlmalloc;
'''


def main():
    kind, root = sys.argv[1], pathlib.Path(sys.argv[2])
    if kind == "gatk":
        manifest = root / "crates/gatk-cli/Cargo.toml"
        source = root / "crates/gatk-cli/src/main.rs"
        m = manifest.read_text()
        # main has `mimalloc = ["dep:mimalloc"]` under [features]; rename it alloc-mi.
        m = m.replace('mimalloc = ["dep:mimalloc"]', 'alloc-mi = ["dep:mimalloc"]\n' + FEATURES)
        m = m.replace("[dependencies]\n", "[dependencies]" + DEPS, 1)
        s = source.read_text().replace('#[cfg(feature = "mimalloc")]', '#[cfg(feature = "alloc-mi")]')
        s = s.replace("\nfn main()", STATICS + "\nfn main()", 1)
    else:
        manifest = root / "crates/picard-analysis/Cargo.toml"
        source = root / "crates/picard-analysis/src/lib.rs"
        m = manifest.read_text()
        # mimalloc is unconditional on main; make it the alloc-mi feature, everything else opts out.
        m = m.replace('mimalloc = { version = "=0.1.52", default-features = false }',
                      'mimalloc = { version = "=0.1.52", default-features = false, optional = true }')
        m = m.replace('libmimalloc-sys = { version = "=0.1.49", default-features = false, features = ["extended"] }',
                      'libmimalloc-sys = { version = "=0.1.49", default-features = false, features = ["extended"], optional = true }')
        m = m.replace("system-allocator = []", 'system-allocator = []\nalloc-mi = ["dep:mimalloc", "dep:libmimalloc-sys"]\n' + FEATURES)
        m = m.replace("[dependencies]\n", "[dependencies]" + DEPS, 1)
        s = source.read_text().replace('#[cfg(not(feature = "system-allocator"))]', '#[cfg(feature = "alloc-mi")]')
        s = s.replace("\npub mod ", STATICS + "\npub mod ", 1)
    assert "alloc-mi" in m and "alloc-talc" in m and "BENCH_ALLOC" in s, kind
    manifest.write_text(m)
    source.write_text(s)


if __name__ == "__main__":
    main()
