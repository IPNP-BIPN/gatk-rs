#!/bin/bash
# measure.sh BINARIES REFERENCE BAM OUT: peak resident memory and CPU of HaplotypeCaller on 4 threads, by build, by fgkl's kernel
# and by glibc's arenas; each case twice, alternated, then the whole contig once. Fails if two runs of a region differ in a record.
set -euo pipefail
bin=$1 reference=$2 bam=$3 out=$4; mkdir -p "$out"; chmod +x "$bin"/*/gatk-rs
summary=${GITHUB_STEP_SUMMARY:-/dev/stdout}; table=$out/table.txt; : > "$table"
heavy=chr20:28000000-30500000
{ grep -m1 'model name' /proc/cpuinfo || true; echo; echo '| build | fgkl | arenas | region | RSS, MiB | CPU, s | wall, s | records |'; echo '|---|---|---|---|---:|---:|---:|---|'; } >> "$table"
run() { # build, kernel (- for the default), arenas (- for the default), region
  local vcf=$out/run.vcf.gz log=$out/run.log set=()
  [ "$2" = - ] || set+=("GATK_RS_FGKL_PAIRHMM=$2")
  [ "$3" = - ] || set+=("MALLOC_ARENA_MAX=$3")
  env RAYON_NUM_THREADS=4 ${set[@]+"${set[@]}"} /usr/bin/time -f '%M %U %S %e' -o "$out/time" "$bin/$1/gatk-rs" HaplotypeCaller \
    -R "$reference" -I "$bam" -L "$4" --native-pair-hmm-threads 4 --add-output-vcf-command-line false -O "$vcf" > "$log" 2>&1 \
    || { tail -20 "$log"; exit 1; }
  local records; records=$(gzip -dc "$vcf" | grep -v '^##' | sha256sum | cut -c1-12)
  echo "$4 $records" >> "$out/records.txt"
  awk -v a="| $1 | $2 | $3 | $4 |" -v r="$records" '{printf "%s %.0f | %.1f | %.1f | %s |\n", a, $1/1024, $2+$3, $4, r}' "$out/time" | tee -a "$table"
}
for round in 1 2; do
  for build in 1ae8d1404 c01f84209 head patched bands; do run "$build" - - "$heavy"; done
  for build in head patched; do for kernel in avx2-float avx512-float; do run "$build" "$kernel" - "$heavy"; done; done
  for build in 1ae8d1404 c01f84209 head patched bands; do run "$build" - 2 "$heavy"; done
done
for build in 1ae8d1404 c01f84209 head patched bands; do run "$build" - - chr20; done
for build in head patched bands; do run "$build" - 2 chr20; done
rm -f "$out"/run.* "$out/time"; cat "$table" >> "$summary"
[ "$(sort -u "$out/records.txt" | wc -l)" -eq 2 ] || { echo "::error::the records differ between runs"; sort "$out/records.txt" | uniq -c; exit 1; }
