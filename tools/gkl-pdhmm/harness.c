// Oracle harness: drives GKL 0.9.1's libgkl_pdhmm.so (the one in the GATK 4.7.0.0 jar) through the
// JNI entry points VectorLoglessPairPDHMM reaches (initNative, computeLikelihoodsNative), with a
// fake JNIEnv, so GKL's own batching (JavaData) decides which pairs run in vector lanes.
// usage: harness <libgkl_pdhmm.so> <in.txt> <out.txt> [dump-prefix]
// in: "B nreads nhaps", then nreads "R bases q i d c" and nhaps "H bases pd", every field in hex.
// out: per batch, each likelihood's f64 bits, read-major (GKL's own order), one per line; or one
//   line "! <class>: <message>" for a batch GKL throws on.
// GKL_AVX=fastest|scalar|avx2|avx512 (default fastest), GKL_OMP=fastest|enable|disable (default
// disable), GKL_THREADS (default 1), GKL_MEM_MB (default 1024; GKL takes the smaller of it and the
// host's free RAM), GKL_FTZ=1 sets MXCSR.FTZ first, as IntelPairHmm's initNative leaves it.
// dump-prefix: writes GKL's tables after initNative: <prefix>.ph2pr.bin (255 f64),
// <prefix>.m2m.bin (32640 f64), <prefix>.log10init.bin (1 f64).
// Build: gcc -O1 -o harness harness.c -ldl (glibc x86-64 host; links nothing of GKL at build time).
#include <dlfcn.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <xmmintrin.h>

typedef struct { int len; void *data; } Arr;
typedef struct { Arr *f[8]; } Obj;
static const char *FIELDS[8] = {"", "readBases", "readQuals", "insertionGOP", "deletionGOP",
                                "overallGCP", "haplotypeBases", "haplotypePDBases"};
static void *fn[300];
static void *env_tab = fn;
static void *env = &env_tab;
static char thrown[1024];

static void *Bad(void) { fprintf(stderr, "unexpected JNI call\n"); exit(4); }
static void *FindClass(void *e, const char *name) { return (void *)name; }
static int ThrowNew(void *e, const char *cls, const char *msg) {
  if (!thrown[0]) snprintf(thrown, sizeof thrown, "%s: %s", cls, msg);
  return 0;
}
static void FatalError(void *e, const char *msg) { fprintf(stderr, "FatalError %s\n", msg); exit(5); }
static void Nop(void *e, void *r) {}
static void *GetFieldID(void *e, void *c, const char *n, const char *s) {
  for (int i = 1; i < 8; i++) if (!strcmp(n, FIELDS[i])) return (void *)(intptr_t)i;
  return NULL;
}
static void *GetObjectField(void *e, Obj *o, void *fid) { return o->f[(intptr_t)fid]; }
static int GetArrayLength(void *e, Arr *a) { return a->len; }
static void *GetObjectArrayElement(void *e, Arr *a, int i) { return ((void **)a->data)[i]; }
static void GetByteArrayRegion(void *e, Arr *a, int start, int len, char *buf) {
  memcpy(buf, (char *)a->data + start, len);
}
static void *GetElems(void *e, Arr *a, void *isCopy) { if (isCopy) *(char *)isCopy = 0; return a->data; }
static void Release(void *e, void *a, void *p, int m) {}

static Arr *hexbytes(const char *h) {
  int n = (int)strlen(h) / 2;
  Arr *a = malloc(sizeof *a);
  char *d = malloc(n ? n : 1);
  for (int k = 0; k < n; k++) { unsigned v; sscanf(h + 2 * k, "%2x", &v); d[k] = (char)v; }
  a->len = n; a->data = d;
  return a;
}

static int level(const char *v, const char **names, int n, int dflt) {
  if (!v) return dflt;
  for (int i = 0; i < n; i++) if (!strcmp(v, names[i])) return i;
  fprintf(stderr, "unknown setting %s\n", v); exit(1);
}

static void dump(void *h, const char *prefix, const char *what, const char *sym, int deref, int index, size_t n) {
  char **p = dlsym(h, sym);
  if (!p) { fprintf(stderr, "no %s\n", sym); exit(2); }
  double *src = deref ? ((double **)p)[index] : (double *)p;
  char name[512];
  snprintf(name, sizeof name, "%s.%s.bin", prefix, what);
  FILE *o = fopen(name, "wb");
  fwrite(src, sizeof(double), n, o);
  fclose(o);
}

int main(int argc, char **argv) {
  for (int k = 0; k < 300; k++) fn[k] = (void *)Bad;
  fn[6] = (void *)FindClass; fn[14] = (void *)ThrowNew; fn[17] = (void *)Nop; fn[18] = (void *)FatalError;
  fn[23] = (void *)Nop; fn[94] = (void *)GetFieldID; fn[95] = (void *)GetObjectField;
  fn[171] = (void *)GetArrayLength; fn[173] = (void *)GetObjectArrayElement;
  fn[190] = (void *)GetElems; fn[198] = (void *)Release; fn[200] = (void *)GetByteArrayRegion;
  if (getenv("GKL_FTZ")) _MM_SET_FLUSH_ZERO_MODE(_MM_FLUSH_ZERO_ON);
  void *h = dlopen(argv[1], RTLD_NOW);
  if (!h) { fprintf(stderr, "%s\n", dlerror()); return 1; }
  void (*init)(void *, void *, void *, void *, int, int, int, int) =
      dlsym(h, "Java_com_intel_gkl_pdhmm_IntelPDHMM_initNative");
  void (*comp)(void *, void *, Arr *, Arr *, Arr *) =
      dlsym(h, "Java_com_intel_gkl_pdhmm_IntelPDHMM_computeLikelihoodsNative");
  const char *avx[] = {"fastest", "scalar", "avx2", "avx512"};
  const char *omp[] = {"fastest", "enable", "disable"};
  const char *t = getenv("GKL_THREADS"), *m = getenv("GKL_MEM_MB");
  init(env, 0, "ReadDataHolder", "HaplotypeDataHolder", level(getenv("GKL_OMP"), omp, 3, 2),
       t ? atoi(t) : 1, level(getenv("GKL_AVX"), avx, 4, 0), m ? atoi(m) : 1024);
  if (thrown[0]) { fprintf(stderr, "initNative: %s\n", thrown); return 3; }
  if (argc > 4) {
    dump(h, argv[4], "ph2pr", "_ZZN16ProbabilityCache11getInstanceEvE8instance", 1, 2, 255);
    dump(h, argv[4], "m2m", "_ZZN16ProbabilityCache11getInstanceEvE8instance", 1, 1, 255 * 256 / 2);
    dump(h, argv[4], "log10init", "INITIAL_CONDITION_LOG10", 0, 0, 1);
  }
  FILE *in = fopen(argv[2], "r"), *out = fopen(argv[3], "w");
  static char line[1 << 22];
  long pairs = 0;
  while (fgets(line, sizeof line, in)) {
    int nr, nh;
    if (sscanf(line, "B %d %d", &nr, &nh) != 2) continue;
    Obj **reads = malloc(nr * sizeof *reads), **haps = malloc(nh * sizeof *haps);
    for (int r = 0; r < nr; r++) {
      fgets(line, sizeof line, in);
      Obj *o = calloc(1, sizeof *o);
      char *x = strtok(line + 2, " \n");
      for (int k = 1; k <= 5; k++, x = strtok(NULL, " \n")) o->f[k] = hexbytes(x);
      reads[r] = o;
    }
    for (int a = 0; a < nh; a++) {
      fgets(line, sizeof line, in);
      Obj *o = calloc(1, sizeof *o);
      o->f[6] = hexbytes(strtok(line + 2, " \n"));
      o->f[7] = hexbytes(strtok(NULL, " \n"));
      haps[a] = o;
    }
    Arr ra = {nr, reads}, ha = {nh, haps};
    double *res = calloc((size_t)nr * nh, sizeof(double));
    Arr la = {nr * nh, res};
    thrown[0] = 0;
    comp(env, 0, &ra, &ha, &la);
    if (thrown[0]) {
      fprintf(out, "! %s\n", thrown);
    } else {
      for (long k = 0; k < (long)nr * nh; k++) {
        uint64_t b;
        memcpy(&b, &res[k], 8);
        fprintf(out, "%016llx\n", (unsigned long long)b);
      }
    }
    pairs += (long)nr * nh;
    free(res);
  }
  fclose(out);
  fprintf(stderr, "%ld pairs\n", pairs);
  return 0;
}
