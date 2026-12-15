#include <stdint.h>
#include <float.h>
#include <fenv.h>
_Static_assert(FLT_RADIX==2 && DBL_MANT_DIG==53 && DBL_MAX_EXP==1024 && FLT_EVAL_METHOD==0, "strict binary64 required");
static inline double sk_cos_turn64(uint64_t h) {
 const uint64_t half=UINT64_C(1)<<63, quarter=UINT64_C(1)<<62;
 int neg=(int)(h>>63); uint64_t v=h&(half-1);
 if(v>quarter){v=half-v;neg^=1;}
 const double x=((double)v*0x1p-64)*0x1.921fb54442d18p+2, y=x*x;
 const double c[11]={0x1p0,-0x1p-1,0x1.5555555555555p-5,-0x1.6c16c16c16c17p-10,0x1.a01a01a01a01ap-16,-0x1.27e4fb7789f5cp-22,0x1.1eed8eff8d898p-29,-0x1.93974a8c07c9dp-37,0x1.ae7f3e733b81fp-45,-0x1.6827863b97d97p-53,0x1.e542ba4020225p-62};
 double p=c[10];for(int j=9;j>=0;--j) p=p*y+c[j]; return neg?-p:p;
}
// Square-root-time search for n < N with |cos(n t1) + 2 cos(n t2)| < s0.
// Levels j = 0..K-1: N_j, q_j (= N_{j+1}), M_j, s_j. Base: all n < N_K with |g| < s_K.
// Every n < N_j with |g(n)| < s_j is r + m q_j with r < q_j, m < M_j, and |g(r)| < s_{j+1} (Lipschitz),
// so a depth-first expansion from the base set finds all of them.
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <stdint.h>
typedef unsigned __int128 u128;
static u128 A1, A2;
static int K;
static uint64_t Nn[64], q[64], M[64];
static double s[64];
static double sbase;
static uint64_t evals = 0, hits = 0;
static double gmin = 10; static uint64_t nmin = 0;
static FILE *out;
static inline double g(uint64_t n) {
    u128 x1 = A1 * (u128)n, x2 = A2 * (u128)n;           // mod 2^128 automatically
    evals++;
    return sk_cos_turn64((uint64_t)(x1>>64)) + 2*sk_cos_turn64((uint64_t)(x2>>64));
}
static void visit(int j, uint64_t n, double gv) {   // n < N_j... here n is a member of level j's set (j = K means base)
    if (j == 0) {
        hits++; fprintf(out, "%llu %a\n", (unsigned long long)n, gv);
        if (fabs(gv) < gmin && n >= 400) { gmin = fabs(gv); nmin = n; }
        return;
    }
    int L = j - 1;
    for (uint64_t m = 0; m < M[L]; m++) {
        uint64_t c = n + m * q[L];
        if (c >= Nn[L]) break;
        double v = g(c);
        if (fabs(v) < s[L]) visit(L, c, v);
    }
}
static u128 parse128(const char *str) { u128 x = 0; for (; *str; str++) x = x*10 + (*str - '0'); return x; }
int main(int argc, char **argv) {
    if (argc!=5 || fegetround()!=FE_TONEAREST) return 2;
    // argv: paramfile lo hi outfile   (base range [lo, hi) of n < N_K)
    FILE *f = fopen(argv[1], "r"); char b1[64], b2[64];
    if (fscanf(f, "%63s %63s %d", b1, b2, &K) != 3) return 1;
    A1 = parse128(b1); A2 = parse128(b2);
    for (int j = 0; j < K; j++) {
        unsigned long long a, b, c;
        if (fscanf(f, "%llu %llu %llu %lf", &a, &b, &c, &s[j]) != 4) return 1;
        Nn[j] = a; q[j] = b; M[j] = c;
    }
    unsigned long long NK; if (fscanf(f, "%llu %lf", &NK, &sbase) != 2) return 1;
    Nn[K] = NK; fclose(f);
    uint64_t lo = strtoull(argv[2], 0, 10), hi = strtoull(argv[3], 0, 10);
    if (hi > Nn[K]) hi = Nn[K];
    out = fopen(argv[4], "w");
    for (uint64_t n = lo; n < hi; n++) { double v = g(n); if (fabs(v) < sbase) visit(K, n, v); }
    fprintf(stderr, "evals %llu hits %llu min|g| %.6e at n=%llu\n", (unsigned long long)evals, (unsigned long long)hits, gmin, (unsigned long long)nmin);
    fclose(out); return 0;
}
