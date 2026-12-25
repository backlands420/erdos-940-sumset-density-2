// Reviewer B, r=4: A3 = (A2 + A) as full bitmap over [0,X]; then A4 = A3 + A via per-word shift-OR with early exit.
// A = 4-full numbers incl 0 and 1. Counts n in [1,X] that are sums of exactly 4 elements of A (= at most 4 4-full numbers).
#include "full.h"
#include <omp.h>

static u64 *A; static size_t nA;
static u64 *A2; static size_t nA2;
static u64 *B3; static u64 NW; // bitmap words
static u64 X;

static size_t lb(const u64 *v, size_t n, u64 key){ size_t lo=0,hi=n; while(lo<hi){ size_t m=(lo+hi)/2; if(v[m]<key) lo=m+1; else hi=m; } return lo; }

// bits B3[p..p+63], p may be negative (bits at negative positions = 0). Bitmap padded with 2 zero words at end.
static inline u64 win(long long p){
  if(p<0){ if(p<=-64) return 0; return win(0) << (unsigned)(-p); }
  u64 q = (u64)p>>6; unsigned off = (unsigned)(p&63);
  if(!off) return B3[q];
  return (B3[q]>>off) | (B3[q+1]<<(64-off));
}

int main(int argc,char**argv){
  X = strtoull(argv[1],0,10); int r=4; if(argc>2) r=atoi(argv[2]);
  double t0=omp_get_wtime();
  size_t nf; u64 *F = gen_full(r,X,&nf);
  nA = nf+1; A = malloc(nA*8); A[0]=0; memcpy(A+1,F,nf*8);
  printf("r=%d X=%llu  #r-full incl 1 = %zu, |A| incl 0 = %zu\n",r,X,nf,nA);
  // A2: all a+b, a<=b, <=X, sorted unique
  size_t cap=0; for(size_t i=0;i<nA;i++) for(size_t j=i;j<nA && A[i]+A[j]<=X;j++) cap++;
  A2 = malloc(cap*8); nA2=0;
  for(size_t i=0;i<nA;i++) for(size_t j=i;j<nA && A[i]+A[j]<=X;j++) A2[nA2++]=A[i]+A[j];
  qsort(A2,nA2,8,cmpu64);
  size_t d=0; for(size_t i=0;i<nA2;i++) if(i==0||A2[i]!=A2[i-1]) A2[d++]=A2[i];
  printf("pairs a<=b: %zu, |A2| distinct incl 0 = %zu   (%.1fs)\n",cap,d,omp_get_wtime()-t0); nA2=d;
  fflush(stdout);
  // B3 bitmap over [0,X]
  NW = X/64 + 1; B3 = calloc(NW+2,8);
  const u64 SEGW = 1<<15; // words per segment (2^21 bits = 256KB)
  u64 nseg = (NW+SEGW-1)/SEGW;
  #pragma omp parallel for schedule(dynamic,4)
  for(u64 s=0;s<nseg;s++){
    u64 w0=s*SEGW, w1=w0+SEGW; if(w1>NW) w1=NW;
    u64 L=w0*64, R=w1*64; if(R>X+1) R=X+1;   // positions [L,R)
    for(size_t ia=0; ia<nA && A[ia]<R; ia++){
      u64 a=A[ia];
      size_t lo = (L>a)? lb(A2,nA2,L-a) : 0;
      size_t hi = lb(A2,nA2,R-a);
      for(size_t k=lo;k<hi;k++){ u64 v=A2[k]+a; B3[v>>6] |= 1ULL<<(v&63); }
    }
  }
  u64 c3=0;
  #pragma omp parallel for reduction(+:c3)
  for(u64 w=0;w<NW;w++) c3+=__builtin_popcountll(B3[w]);
  c3 -= (B3[0]&1); // exclude n=0
  printf("S_3 analogue (sums of <=3 r-full in [1,X]) = %llu   (%.1fs)\n",c3,omp_get_wtime()-t0); fflush(stdout);
  // A4 count
  u64 total=0, nonrep=0; u64 sumtries=0;
  const u64 SEG2 = 1<<14;
  u64 nseg2=(NW+SEG2-1)/SEG2;
  #pragma omp parallel reduction(+:total,sumtries)
  {
    u64 *acc = malloc(SEG2*8), *full=malloc(SEG2*8); unsigned *lst=malloc(SEG2*sizeof(unsigned));
    #pragma omp for schedule(dynamic,8)
    for(u64 s=0;s<nseg2;s++){
      u64 w0=s*SEG2, w1=w0+SEG2; if(w1>NW) w1=NW; unsigned nw=(unsigned)(w1-w0), nl=0;
      for(unsigned i=0;i<nw;i++){
        u64 w=w0+i, m=~0ULL;
        if(w==0) m &= ~1ULL;                       // n=0 excluded
        if(w*64+63 > X){ u64 nb = X - w*64 + 1; m &= (nb>=64)? ~0ULL : ((1ULL<<nb)-1); }
        full[i]=m; acc[i]=0; if(m) lst[nl++]=i;
      }
      u64 maxn = w1*64;
      for(size_t ia=0; ia<nA && nl && A[ia]<maxn; ia++){
        long long a=(long long)A[ia]; unsigned nn=0;
        for(unsigned t=0;t<nl;t++){ unsigned i=lst[t]; long long p=(long long)((w0+i)*64)-a;
          u64 v = acc[i] | win(p); acc[i]=v; if((v&full[i])!=full[i]) lst[nn++]=i; }
        sumtries+=nl; nl=nn;
      }
      for(unsigned i=0;i<nw;i++) total += __builtin_popcountll(acc[i]&full[i]);
    }
    free(acc);free(full);free(lst);
  }
  printf("S_%d(%llu) = %llu   non-representable in [1,X] = %llu   window-ops=%llu  (%.1fs)\n",r,X,total,X-total,sumtries,omp_get_wtime()-t0);
  return 0;
}
