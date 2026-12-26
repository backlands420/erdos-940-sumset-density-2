// Independent r-full number generator (reviewer B). Generates all r-full n <= X, n >= 1 (1 included).
#include <stdint.h>
#include <stdlib.h>
#include <stdio.h>
#include <string.h>

typedef unsigned long long u64;

static int *gp_primes; static int gp_np;
static u64 *gf_out; static size_t gf_n, gf_cap;

static void gf_push(u64 v){
  if(gf_n==gf_cap){ gf_cap = gf_cap? gf_cap*2 : 1024; gf_out = realloc(gf_out, gf_cap*sizeof(u64)); }
  gf_out[gf_n++] = v;
}
// recursive: current value cur, may multiply by primes with index >= idx, each with exponent >= r
static void gf_rec(u64 cur, int idx, int r, u64 X){
  gf_push(cur);
  for(int i=idx;i<gp_np;i++){
    u64 p = gp_primes[i];
    // compute p^r, check cur*p^r <= X without overflow
    u64 lim = X / cur;          // need p^e <= lim
    u64 pe = 1; int ok=1;
    for(int e=0;e<r;e++){ if(pe > lim / p){ ok=0; break; } pe *= p; }
    if(!ok) break;              // primes increasing: p^r > lim for all larger p too
    while(1){
      gf_rec(cur*pe, i+1, r, X);
      if(pe > lim / p) break;
      pe *= p;
    }
  }
}
static int cmpu64(const void*a,const void*b){ u64 x=*(const u64*)a,y=*(const u64*)b; return x<y?-1:x>y; }
// returns sorted array of r-full numbers in [1,X]; *cnt = count
static u64* gen_full(int r, u64 X, size_t *cnt){
  // primes up to floor(X^(1/r)) + 1
  u64 lim=1; while(1){ u64 t=lim+1, pw=1; int ok=1; for(int e=0;e<r;e++){ if(pw > X / t){ok=0;break;} pw*=t; } if(!ok)break; lim=t; }
  // lim = floor(X^(1/r))
  char *s = calloc(lim+2,1); gp_primes = malloc(sizeof(int)*(lim+2)); gp_np=0;
  for(u64 i=2;i<=lim;i++){ if(!s[i]){ gp_primes[gp_np++]=(int)i; for(u64 j=i*i;j<=lim;j+=i) s[j]=1; } }
  free(s);
  gf_out=NULL; gf_n=gf_cap=0;
  gf_rec(1,0,r,X);
  qsort(gf_out,gf_n,sizeof(u64),cmpu64);
  for(size_t i=1;i<gf_n;i++) if(gf_out[i]==gf_out[i-1]){ fprintf(stderr,"dup in gen!\n"); exit(1);}
  *cnt=gf_n; return gf_out;
}
