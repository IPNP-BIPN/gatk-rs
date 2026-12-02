/* x86 FTZ (as GKL's initNative sets it) on products at the MIN_POSITIVE boundary: prints each
   product's bits. The port's pairhmm_gkl test holds the same cases. */
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <xmmintrin.h>
static volatile float fa, fb; static volatile double da, db;
int main(void) {
  _mm_setcsr(_mm_getcsr() | 0x8000);
  struct { uint64_t a, b; } f[] = {{13777217, 10215233}, {13777216, 10215234}},
                           d[] = {{9007199254740991ULL, 4503599627370496ULL}, {9007199244740992ULL, 4503599632370496ULL}};
  for (int k = 0; k < 2; k++) { fa = ldexpf((float)f[k].a, -24); fb = ldexpf((float)f[k].b, -23 - 126);
    float p = fa * fb, q = fmaf(fa, fb, 0.0f); uint32_t pb, qb; __builtin_memcpy(&pb, &p, 4); __builtin_memcpy(&qb, &q, 4);
    printf("f32 %s mul %08x fma %08x\n", k ? "keep " : "flush", pb, qb); }
  for (int k = 0; k < 2; k++) { da = ldexp((double)d[k].a, -53); db = ldexp((double)d[k].b, -52 - 1022);
    double p = da * db, q = fma(da, db, 0.0); uint64_t pb, qb; __builtin_memcpy(&pb, &p, 8); __builtin_memcpy(&qb, &q, 8);
    printf("f64 %s mul %016llx fma %016llx\n", k ? "keep " : "flush", (unsigned long long)pb, (unsigned long long)qb); }
  /* An exact tiny product (2^-127, no rounding): flushed too, or kept as a subnormal? */
  { fa = 0.5f; fb = ldexpf(1.0f, -126); float p = fa * fb, q = fmaf(fa, fb, 0.0f); uint32_t pb, qb;
    __builtin_memcpy(&pb, &p, 4); __builtin_memcpy(&qb, &q, 4); printf("f32 exact mul %08x fma %08x\n", pb, qb); }
  return 0; }
