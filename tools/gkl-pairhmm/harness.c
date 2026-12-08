// Oracle harness: drives GKL's libgkl_pairhmm(.so|_omp.so) JNI entry points through a fake JNIEnv.
// usage: harness <lib.so> <in.txt> <out.txt> [dump-tables-prefix]
// in: lines "B nreads nhaps", then nreads "R bases qhex ihex dhex chex", then nhaps "H bases".
// out: per pair (read-major): "<likelihood f64 bits> <f32 kernel bits> <f64 kernel bits>".
// GKL_KERNEL=avx|avx512 replaces initNative's CPUID choice (avx512 needs an AVX-512 host; default:
// keep initNative's choice); the raw kernel columns come from the same kernel.
// GKL_USE_DOUBLE=1 is --native-pair-hmm-use-double-precision; GKL_THREADS sizes the OMP pool.
// Build: gcc -O1 -o harness harness.c -ldl (glibc host; links nothing of GKL at build time).
#include <dlfcn.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>
typedef struct { int len; void *data; } Arr;           // byte/double/object arrays
typedef struct { Arr *f[6]; } Obj;                       // read or hap holder: fields by id
static const char *FIELDS[6] = {"readBases","readQuals","insertionGOP","deletionGOP","overallGCP","haplotypeBases"};
static void *fn[300];
static void *env_tab = fn; static void *env = &env_tab;
static void *GetFieldID(void *e, void *c, const char *n, const char *s){ for(int i=0;i<6;i++) if(!strcmp(n,FIELDS[i])) return (void*)(intptr_t)(i+1); fprintf(stderr,"field %s\n",n); exit(3);}
static int GetArrayLength(void *e, Arr *a){ return a->len; }
static void *GetObjectArrayElement(void *e, Arr *a, int i){ return ((void**)a->data)[i]; }
static void *GetObjectField(void *e, Obj *o, void *fid){ return o->f[(intptr_t)fid-1]; }
static void *GetElems(void *e, Arr *a, void *isCopy){ if(isCopy) *(char*)isCopy=0; return a->data; }
static void Release(void *e, void *a, void *p, int m){}
static int ExceptionCheck(void *e){ return 0; }
static void *Bad(void){ fprintf(stderr,"unexpected JNI call\n"); exit(4); }
typedef struct { int rslen, haplen; const char *q,*i,*d,*c,*hap,*rs; } testcase;
static Arr *bytes(const char *src, int n){ Arr *a=malloc(sizeof *a); a->len=n; a->data=malloc(n?n:1); memcpy(a->data,src,n); return a;}
static Arr *hexbytes(const char *h, int n){ Arr *a=malloc(sizeof *a); a->len=n; char *d=malloc(n?n:1); for(int k=0;k<n;k++){ unsigned v; sscanf(h+2*k,"%2x",&v); d[k]=(char)v;} a->data=d; return a;}
int main(int argc, char **argv){
  for(int k=0;k<300;k++) fn[k]=(void*)Bad;
  fn[94]=(void*)GetFieldID; fn[95]=(void*)GetObjectField; fn[171]=(void*)GetArrayLength; fn[173]=(void*)GetObjectArrayElement;
  fn[184]=(void*)GetElems; fn[187]=(void*)GetElems; fn[190]=(void*)GetElems; fn[192]=(void*)Release; fn[195]=(void*)Release; fn[198]=(void*)Release;
  fn[228]=(void*)ExceptionCheck;
  void *h=dlopen(argv[1],RTLD_NOW); if(!h){fprintf(stderr,"%s\n",dlerror()); return 1;}
  void (*init)(void*,void*,void*,void*,unsigned char,int)=dlsym(h,"Java_com_intel_gkl_pairhmm_IntelPairHmm_initNative");
  void (*comp)(void*,void*,Arr*,Arr*,Arr*)=dlsym(h,"Java_com_intel_gkl_pairhmm_IntelPairHmm_computeLikelihoodsNative");
  const char *usedouble=getenv("GKL_USE_DOUBLE"); const char *thr=getenv("GKL_THREADS");
  init(env,0,0,0,usedouble?1:0,thr?atoi(thr):1);
  float (**gf)(testcase*)=dlsym(h,"g_compute_full_prob_float");
  double (**gd)(testcase*)=dlsym(h,"g_compute_full_prob_double");
  const char *kern=getenv("GKL_KERNEL");
  if(kern && !strcmp(kern,"avx")){ *gf=dlsym(h,"_Z22compute_full_prob_avxsIfET_P8testcase"); *gd=dlsym(h,"_Z22compute_full_prob_avxdIdET_P8testcase"); }
  else if(kern && !strcmp(kern,"avx512")){ *gf=dlsym(h,"_Z25compute_full_prob_avx512sIfET_P8testcase"); *gd=dlsym(h,"_Z25compute_full_prob_avx512dIdET_P8testcase"); }
  else if(kern){ fprintf(stderr,"GKL_KERNEL=%s: avx or avx512\n",kern); return 1; }
  float (*kf)(testcase*)=*gf; double (*kd)(testcase*)=*gd;
  fprintf(stderr,"kernel: %s\n", kf==dlsym(h,"_Z25compute_full_prob_avx512sIfET_P8testcase")?"avx512":"avx");
  if(argc>4){ // dump the static tables, filled by the first kernel call's Context ctor
    testcase t={1,1,"\x1e","\x2d","\x2d","\x0a","A","A"}; kf(&t); kd(&t);
    const char *names[]={"_ZN11ContextBaseIfE5ph2prE","_ZN11ContextBaseIfE16matchToMatchProbE","_ZN11ContextBaseIdE5ph2prE","_ZN11ContextBaseIdE16matchToMatchProbE","_ZN11ContextBaseIfE16INITIAL_CONSTANTE","_ZN11ContextBaseIfE22LOG10_INITIAL_CONSTANTE","_ZN11ContextBaseIdE16INITIAL_CONSTANTE","_ZN11ContextBaseIdE22LOG10_INITIAL_CONSTANTE","_ZN11ContextBaseIfE16jacobianLogTableE","_ZN11ContextBaseIdE16jacobianLogTableE"};
    size_t sizes[]={128*4,32640*4,128*8,32640*8,4,4,8,8,80001*4,80001*8};
    for(int k=0;k<10;k++){ void *p=dlsym(h,names[k]); if(!p){fprintf(stderr,"no %s\n",names[k]); return 2;} char fnm[512]; snprintf(fnm,512,"%s.%d.bin",argv[4],k); FILE *o=fopen(fnm,"wb"); fwrite(p,1,sizes[k],o); fclose(o);} }
  FILE *in=fopen(argv[2],"r"), *out=fopen(argv[3],"w");
  static char line[1<<20]; long pairs=0;
  while(fgets(line,sizeof line,in)){
    int nr,nh; if(sscanf(line,"B %d %d",&nr,&nh)!=2) continue;
    Obj **reads=malloc(nr*sizeof *reads), **haps=malloc(nh*sizeof *haps);
    for(int r=0;r<nr;r++){ fgets(line,sizeof line,in); char *b=strtok(line+2," \n"); int n=strlen(b); Obj *o=calloc(1,sizeof *o); o->f[0]=bytes(b,n);
      for(int k=1;k<5;k++){ char *x=strtok(NULL," \n"); o->f[k]=hexbytes(x,n);} reads[r]=o; }
    for(int a=0;a<nh;a++){ fgets(line,sizeof line,in); char *b=strtok(line+2," \n"); Obj *o=calloc(1,sizeof *o); o->f[5]=bytes(b,strlen(b)); haps[a]=o; }
    Arr ra={nr,reads}, ha={nh,haps}; double *res=malloc(sizeof(double)*nr*nh); Arr la={nr*nh,res};
    struct timespec t0,t1; clock_gettime(CLOCK_MONOTONIC,&t0);
    comp(env,0,&ra,&ha,&la);
    clock_gettime(CLOCK_MONOTONIC,&t1);
    if(getenv("GKL_TIME")){ // GATK's call alone, timed; its log10 likelihoods only, read-major
      fprintf(stderr,"computeLikelihoodsNative %d x %d: %.3f s\n",nr,nh,(t1.tv_sec-t0.tv_sec)+(t1.tv_nsec-t0.tv_nsec)/1e9);
      for(long k=0;k<(long)nr*nh;k++){ uint64_t lb; memcpy(&lb,&res[k],8); fprintf(out,"%016llx\n",(unsigned long long)lb); pairs++; }
      continue;
    }
    for(int r=0;r<nr;r++) for(int a=0;a<nh;a++){
      Obj *R=reads[r]; testcase t={R->f[0]->len,haps[a]->f[5]->len,R->f[1]->data,R->f[2]->data,R->f[3]->data,R->f[4]->data,haps[a]->f[5]->data,R->f[0]->data};
      float f=kf(&t); double d=kd(&t); uint64_t lb,db; uint32_t fb; double L=res[r*nh+a];
      memcpy(&lb,&L,8); memcpy(&fb,&f,4); memcpy(&db,&d,8);
      fprintf(out,"%016llx %08x %016llx\n",(unsigned long long)lb,fb,(unsigned long long)db); pairs++; }
  }
  fclose(out); fprintf(stderr,"%ld pairs\n",pairs); return 0;
}
