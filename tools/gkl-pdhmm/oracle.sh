#!/bin/sh
# Run GKL's own PDHMM (from the GATK 4.7.0.0 jar) over the port's test vectors.
# usage: oracle.sh GATK_JAR VECTORS OUTDIR [scalar|avx2|avx512 ...]
# Writes OUTDIR/<kernel>.out, and <kernel>.ftz.out with MXCSR.FTZ set first as GKL's PairHMM
# leaves it: per call, each pair's likelihood bits, or the one exception GKL throws. Checks that
# four OpenMP threads give the same, with and without FTZ. Every run takes a 1 MB memory limit, which the vectors'
# largest call needs to be cut in two. Needs gcc, unzip and a glibc x86-64 host.
set -eu
jar=$1 vectors=$2 out=$3; shift 3
here=$(cd "$(dirname "$0")" && pwd)
mkdir -p "$out/gkl"
unzip -o -q -j "$jar" 'com/intel/gkl/native/libgkl_pdhmm.so' -d "$out/gkl"
gcc -O1 -o "$out/harness" "$here/harness.c" -ldl
lib=$out/gkl/libgkl_pdhmm.so
[ $# -gt 0 ] || set -- scalar avx2
for kernel in "$@"; do
  GKL_AVX=$kernel GKL_MEM_MB=1 "$out/harness" "$lib" "$vectors" "$out/$kernel.out"
  GKL_AVX=$kernel GKL_MEM_MB=1 GKL_FTZ=1 "$out/harness" "$lib" "$vectors" "$out/$kernel.ftz.out"
  GKL_AVX=$kernel GKL_MEM_MB=1 GKL_OMP=enable GKL_THREADS=4 "$out/harness" "$lib" "$vectors" "$out/$kernel.omp.out"
  cmp "$out/$kernel.out" "$out/$kernel.omp.out"
  # GATK's default: OpenMP on, and FTZ set before GKL's threads start, so they inherit it.
  GKL_AVX=$kernel GKL_MEM_MB=1 GKL_FTZ=1 GKL_OMP=enable GKL_THREADS=4 "$out/harness" "$lib" "$vectors" "$out/$kernel.ftz.omp.out"
  cmp "$out/$kernel.ftz.out" "$out/$kernel.ftz.omp.out"
done
{ ldd --version | head -1; grep -m1 -o -w -E 'avx512f|avx2|fma' /proc/cpuinfo | sort -u | tr '\n' ' '; echo; } > "$out/host.txt"
