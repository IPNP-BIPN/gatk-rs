/* Per-chunk FNV hashes of glibc log10f over every positive normal float, and of log10 over
   sampled doubles. Same scheme as the Rust test `glibc_log10_matches`. */
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>
static uint64_t sm;
static uint64_t next(void) { uint64_t z = (sm += 0x9e3779b97f4a7c15ULL);
  z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL; z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL; return z ^ (z >> 31); }
static uint64_t sample(void) { uint64_t r = next(), e = 1 + (r >> 2) % 2046, m;
  switch (r & 3) { case 0: m = (r >> 13) & 0xffffffffffffULL; break;               /* mantissa just above 1 */
    case 1: m = 0xfffffffffffffULL - ((r >> 13) & 0xffffffffffffULL); break;          /* just below 2 */
    default: m = (next() & 0xfffffffffffffULL); }
  return (e << 52) | m; }
int main(void) {
  for (uint32_t c = 0x008; c < 0x7f8; c++) { uint64_t h = 0xcbf29ce484222325ULL;
    for (uint32_t b = c << 20; b < (c + 1) << 20; b++) { float x, y; uint32_t yb; memcpy(&x, &b, 4);
      y = log10f(x); memcpy(&yb, &y, 4); h = (h ^ yb) * 0x100000001b3ULL; }
    printf("f %03x %016llx\n", c, (unsigned long long)h); }
  sm = 20261130;
  for (int c = 0; c < 64; c++) { uint64_t h = 0xcbf29ce484222325ULL;
    for (int k = 0; k < (1 << 20); k++) { uint64_t b = sample(), yb; double x, y; memcpy(&x, &b, 8);
      y = log10(x); memcpy(&yb, &y, 8); h = (h ^ yb) * 0x100000001b3ULL; }
    printf("d %03x %016llx\n", c, (unsigned long long)h); }
  return 0; }
