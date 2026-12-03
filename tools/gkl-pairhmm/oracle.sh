#!/bin/sh
# Run GKL's own PairHMM (from the GATK 4.7.0.0 jar) over the port's test vectors.
# usage: oracle.sh GATK_JAR VECTORS OUTDIR [avx|avx512 ...]
# Writes OUTDIR/<kernel>.out (and <kernel>.double.out with --native-pair-hmm-use-double-precision),
# one "likelihood f32 f64" hex line per pair; needs gcc, unzip and a glibc x86-64 host.
set -eu
jar=$1 vectors=$2 out=$3; shift 3
here=$(cd "$(dirname "$0")" && pwd)
mkdir -p "$out/gkl"
unzip -o -q -j "$jar" 'com/intel/gkl/native/libgkl_pairhmm*.so' -d "$out/gkl"
gcc -O1 -o "$out/harness" "$here/harness.c" -ldl
[ $# -gt 0 ] || set -- avx
for kernel in "$@"; do
  GKL_KERNEL=$kernel "$out/harness" "$out/gkl/libgkl_pairhmm.so" "$vectors" "$out/$kernel.out"
  GKL_KERNEL=$kernel GKL_USE_DOUBLE=1 "$out/harness" "$out/gkl/libgkl_pairhmm.so" "$vectors" "$out/$kernel.double.out"
  GKL_KERNEL=$kernel GKL_THREADS=4 "$out/harness" "$out/gkl/libgkl_pairhmm_omp.so" "$vectors" "$out/$kernel.omp.out"
  cmp "$out/$kernel.out" "$out/$kernel.omp.out"
done
{ ldd --version | head -1; grep -m1 -o -w -E 'avx512f|avx2|fma' /proc/cpuinfo | sort -u | tr '\n' ' '; echo; } > "$out/host.txt"
