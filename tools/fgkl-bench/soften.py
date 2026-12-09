#!/usr/bin/env python3
"""THROWAWAY: make assert_eq! in the given test files record a mismatch and go on, so one run
lists every golden difference instead of the first. Inserted after the file's inner attributes."""
import sys
MACRO = r'''
macro_rules! assert_eq {
    ($l:expr, $r:expr $(,)?) => { __soft_eq(&$l, &$r, file!(), line!(), String::new()) };
    ($l:expr, $r:expr, $($arg:tt)+) => { __soft_eq(&$l, &$r, file!(), line!(), format!($($arg)+)) };
}
#[allow(dead_code)]
fn __soft_eq<A: PartialEq<B> + std::fmt::Debug + ?Sized, B: std::fmt::Debug + ?Sized>(
    l: &A, r: &B, f: &str, ln: u32, msg: String,
) {
    if l != r {
        eprintln!("SOFT-FAIL\t{f}:{ln}\t{}\n<<<LEFT\n{l:?}\n<<<RIGHT\n{r:?}\n<<<END", msg.replace('\n', " "));
    }
}
'''
for path in sys.argv[1:]:
    lines = open(path).read().split("\n")
    i = 0
    while i < len(lines) and (lines[i].startswith("//!") or lines[i].startswith("#![") or not lines[i].strip()):
        i += 1
    lines.insert(i, MACRO)
    open(path, "w").write("\n".join(lines))
