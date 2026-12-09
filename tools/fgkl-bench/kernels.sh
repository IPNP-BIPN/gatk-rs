#!/usr/bin/env bash
# THROWAWAY: the kernels measured, and the environment and arguments each one needs.
#   kernels.sh list            the names, for this host
#   kernels.sh env NAME        the env assignments (for `env`)
#   kernels.sh args NAME       the extra tool arguments
set -euo pipefail
avx512=no
if [ "$(uname -m)" = x86_64 ] && grep -m1 '^flags' /proc/cpuinfo | grep -qw avx512f; then avx512=yes; fi
gklv=avx2; [ $avx512 = yes ] && gklv=avx512
case $1 in
  list)
    if [ "$(uname -m)" = x86_64 ]; then
      echo java gkl fgkl-avx2-float fgkl-avx2-double $([ $avx512 = yes ] && echo fgkl-avx512-float fgkl-avx512-double) fgkl-scalar-double
    else
      echo java gkl fgkl-neon-float fgkl-neon-double fgkl-scalar-double
    fi ;;
  env)
    case $2 in
      java) echo "GATK_RS_PAIRHMM_TIMING=1" ;;
      gkl) echo "GATK_RS_PAIRHMM_TIMING=1 GATK_RS_GKL_PAIRHMM=$gklv" ;;
      gkl-forced) echo "GATK_RS_PAIRHMM_TIMING=1 GATK_RS_GKL_PAIRHMM=$gklv GATK_RS_BENCH_FORCE_GKL=1" ;;
      fgkl-*) echo "GATK_RS_PAIRHMM_TIMING=1 GATK_RS_FGKL_PAIRHMM=${2#fgkl-}" ;;
    esac ;;
  args)
    case $2 in gkl) echo "--pair-hmm-implementation AVX_LOGLESS_CACHING" ;; *) echo "" ;; esac ;;
esac
