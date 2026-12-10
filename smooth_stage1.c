// Stage 1 sieve for check_smooth_combined.py (fast C version of the first loop in prime_branches of check_skolem_200000_smooth.py).
// For each prime p in [lo,hi), p not 2,3,5,7,13: list even s mod 2D (D=p-1 split, p+1 inert),
// s = 228 mod gcd(2D,1008), with Re X^s + 2 Re Y^s = 0 mod p.  X=-4+7i, Y=8+i.
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
typedef unsigned __int128 u128; typedef int64_t i64; typedef uint64_t u64;
static u64 mulm(u64 a,u64 b,u64 m){return a*b%m;  /* p < 2^32 so a*b < 2^64 */}
typedef struct{u64 r,i;}G;
static G gm(G a,G b,u64 m){G c; c.r=(mulm(a.r,b.r,m)+m-mulm(a.i,b.i,m))%m; c.i=(mulm(a.r,b.i,m)+mulm(a.i,b.r,m))%m; return c;}
static G gp(G a,u64 e,u64 m){G r={1,0}; while(e){if(e&1)r=gm(r,a,m);a=gm(a,a,m);e>>=1;} return r;}
static u64 gcdu(u64 a,u64 b){while(b){u64 t=a%b;a=b;b=t;}return a;}
int main(int argc,char**argv){
  u64 lo=strtoull(argv[1],0,10), hi=strtoull(argv[2],0,10); if(hi>=(1ULL<<32)) return 1;
  char*sv=calloc(hi,1); for(u64 i=2;i*i<hi;i++) if(!sv[i]) for(u64 j=i*i;j<hi;j+=i) sv[j]=1;
  for(u64 p=lo;p<hi;p++){ if(sv[p]||p<11||p==13) continue;
    u64 D=(p%4==1)?p-1:p+1, P2=2*D, d=gcdu(P2,1008), r0=228%d;
    G X={p-4,7},Y={8,1};
    G A=gp(X,r0,p),B=gp(Y,r0,p),CX=gp(X,d,p),CY=gp(Y,d,p);
    for(u64 s=r0;s<P2;s+=d){ if((A.r+2*B.r)%p==0) printf("%llu %llu\n",(unsigned long long)p,(unsigned long long)s);
      A=gm(A,CX,p); B=gm(B,CY,p);}
  }
  return 0;}
