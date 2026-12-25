// Reviewer B, r=3: S_3(X) by enumerating each multiset {a<=b<=c} of cube-full numbers (incl 0,1) exactly once (up to
// partial-group slack), via pairs (a+b, j=idx(b)) grouped by j-block and sorted by sum, and c = A[k] with j <= k.
// Segmented bitmap per thread, monotone pointers per (k, group).
#include "full.h"
#include <omp.h>

static size_t lb(const u64 *v, size_t n, u64 key){ size_t lo=0,hi=n; while(lo<hi){ size_t m=(lo+hi)/2; if(v[m]<key) lo=m+1; else hi=m; } return lo; }
static int cmpq(const void*a,const void*b){ u64 x=*(const u64*)a,y=*(const u64*)b; return x<y?-1:x>y; }

int main(int argc,char**argv){
  u64 X=strtoull(argv[1],0,10); int r = argc>2? atoi(argv[2]) : 3;
  int G = argc>3? atoi(argv[3]) : 64;
  double t0=omp_get_wtime();
  size_t nf; u64 *F=gen_full(r,X,&nf); size_t nA=nf+1; u64 *A=malloc(nA*8); A[0]=0; memcpy(A+1,F,nf*8);
  if(nA >= (1u<<15) || X >= (1ULL<<37)){ fprintf(stderr,"packing limits exceeded\n"); return 1; }
  size_t B = (nA + G - 1)/G; G = (int)((nA + B - 1)/B);
  printf("r=%d X=%llu  #r-full incl 1 = %zu, |A| incl 0 = %zu, groups G=%d of B=%zu\n",r,X,nf,nA,G,B); fflush(stdout);
  // group g holds pairs i<=j with j in [gB, gB+B), key = (A[i]+A[j])<<15 | j
  size_t *gst = calloc(G+1,sizeof(size_t));
  for(int g=0; g<G; g++){ size_t c=0; for(size_t j=g*B; j<nA && j<(g+1)*B; j++) for(size_t i=0;i<=j && A[i]+A[j]<=X;i++) c++; gst[g+1]=gst[g]+c; }
  size_t NP=gst[G]; u64 *P=malloc(NP*8);
  #pragma omp parallel for schedule(dynamic,1)
  for(int g=0; g<G; g++){ size_t q=gst[g]; for(size_t j=g*B; j<nA && j<(g+1)*B; j++) for(size_t i=0;i<=j && A[i]+A[j]<=X;i++) P[q++]=((A[i]+A[j])<<15)|j;
    qsort(P+gst[g], gst[g+1]-gst[g], 8, cmpq); }
  printf("pairs i<=j: %zu  (%.1fs)\n",NP,omp_get_wtime()-t0); fflush(stdout);

  const u64 SEGB = 1ULL<<23; // bits per segment
  u64 nseg = (X+1 + SEGB-1)/SEGB;
  int nth = omp_get_max_threads();
  u64 nchunk = (u64)nth*16; if(nchunk>nseg) nchunk=nseg;
  u64 total=0; double marks=0, wasted=0;
  #pragma omp parallel reduction(+:total,marks,wasted)
  {
    u64 *bm = malloc(SEGB/8); size_t *ptr = malloc(sizeof(size_t)*nA*G);
    #pragma omp for schedule(dynamic,1)
    for(u64 ch=0; ch<nchunk; ch++){
      u64 s0 = nseg*ch/nchunk, s1 = nseg*(ch+1)/nchunk;
      u64 Ls = s0*SEGB;
      for(size_t k=0;k<nA;k++){ u64 key = (Ls > A[k]) ? ((Ls-A[k])<<15) : 0;
        for(int g=0; g<G; g++) ptr[k*G+g] = gst[g] + lb(P+gst[g], gst[g+1]-gst[g], key); }
      for(u64 s=s0; s<s1; s++){
        u64 L=s*SEGB, R=L+SEGB; if(R>X+1) R=X+1;
        memset(bm,0,SEGB/8);
        size_t kstart = lb(A,nA,(L+2)/3);   // need 3c >= L
        for(size_t k=kstart; k<nA && A[k]<R; k++){
          u64 c=A[k]; u64 lim = (R-c)<<15; u64 base = L - 0; // bit index = sum + c - L
          int gfull = (int)((k+1)/B);       // groups 0..gfull-1 have all j <= k
          for(int g=0; g<gfull; g++){
            size_t p=ptr[k*G+g], e=gst[g+1];
            while(p<e && P[p]<lim){ u64 v=(P[p]>>15)+c-base; bm[v>>6] |= 1ULL<<(v&63); p++; }
            marks += p - ptr[k*G+g]; ptr[k*G+g]=p;
          }
          if(gfull < G){ int g=gfull; size_t p=ptr[k*G+g], e=gst[g+1], p0=p;
            while(p<e && P[p]<lim){ u64 q=P[p]; if((q&32767) <= k){ u64 v=(q>>15)+c-base; bm[v>>6] |= 1ULL<<(v&63); } else wasted+=1; p++; }
            marks += p-p0; ptr[k*G+g]=p; }
        }
        u64 nb = R-L, cnt=0;
        for(u64 w=0; w<nb/64; w++) cnt += __builtin_popcountll(bm[w]);
        if(nb%64) cnt += __builtin_popcountll(bm[nb/64] & ((1ULL<<(nb%64))-1));
        if(L==0) cnt -= (bm[0]&1);
        total += cnt;
      }
    }
    free(bm); free(ptr);
  }
  printf("S_3(%llu) = %llu   non-representable = %llu   pair-visits=%.4g (wasted %.3g)  (%.1fs)\n",X,total,X-total,marks,wasted,omp_get_wtime()-t0);
  return 0;
}
