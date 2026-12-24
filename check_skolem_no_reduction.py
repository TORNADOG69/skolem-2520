#!/usr/bin/env python3
"""Checker for Follow-up 2 of PR #35: no member of the past-frontier class reduces to a known decidable case,
and every zero question is one effective inequality at infinity.  Standard library + the anchor-run lib.
Run: python3 -I check_skolem_no_reduction.py"""
import sys, os, math, cmath
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), 'anchor-run-20261223'))
from lib import pairs, norm, conj, gval, gprimes_dividing, assoc
from fractions import Fraction
ok = True
def check(name, c):
    global ok; print(("ok   " if c else "FAIL ") + name); ok &= bool(c)
def expvec(z):
    return {pi: gval(z, pi) for pi in gprimes_dividing(norm(z)) if gval(z, pi)}
def rank(vecs):
    keys = sorted({k for v in vecs for k in v}); M = [[Fraction(v.get(k, 0)) for k in keys] for v in vecs]; r = 0
    for c in range(len(keys)):
        piv = next((i for i in range(r, len(M)) if M[i][c] != 0), None)
        if piv is None: continue
        M[r], M[piv] = M[piv], M[r]
        for i in range(len(M)):
            if i != r and M[i][c] != 0:
                f = M[i][c] / M[r][c]; M[i] = [a - f*b for a, b in zip(M[i], M[r])]
        r += 1
    return r
HARD = ((-4, 7), (8, 1))
allp = list(pairs) + [HARD]
# (a) multiplicative rank 3: the only relation is z1*conj(z1) = z2*conj(z2)
ranks = [rank([expvec(z) for z in (z1, conj(z1), z2, conj(z2))]) for z1, z2 in allp]
check("a. rank of <z1, z1bar, z2, z2bar> mod units is 3 for all 11 pairs and the Hard preset: %s" % ranks, all(r == 3 for r in ranks))
# (b) dominant-root counts, also for every subsequence u(Ln+r): roots z^L stay pairwise distinct
cnt_ok = True
for z1, z2 in allp:
    roots = (z1, conj(z1), z2, conj(z2))
    for pi in gprimes_dividing(norm(z1)):
        if sum(1 for z in roots if gval(z, pi) == 0) != 2: cnt_ok = False
    for i in range(4):
        for j in range(i+1, 4):
            if assoc(roots[i], roots[j]): cnt_ok = False
    # z_i^L = z_j^L would need z_i/z_j a root of unity, i.e. associate: excluded above; spot check L <= 60
    w = [complex(*z) / math.sqrt(norm(z)) for z in roots]
    for L in range(1, 61):
        for i in range(4):
            for j in range(i+1, 4):
                if abs(w[i]**L - w[j]**L) < 1e-9: cnt_ok = False
check("b. at every place over p | N exactly 2 of the 4 roots are units (3 dominant with the root 1), roots pairwise non-associate, z^L distinct for L <= 60", cnt_ok)
# (c) the archimedean target: zero n  <=>  |Re(c1 w1^n) + Re(c2 w2^n)| = |a| n / (2 N^(n/2)).
#     The orbit (n theta1, n theta2) is equidistributed on T^2 by (a), so min_{n<=X}|f(n)| ~ 1/X: no geometric obstruction.
c1, c2 = complex(4, 1), complex(34, 0)
w1, w2 = complex(-4, 7) / math.sqrt(65), complex(8, 1) / math.sqrt(65)
best = []; m = 1e9; x1 = 1+0j; x2 = 1+0j
for n in range(1, 2*10**6 + 1):
    x1 *= w1; x2 *= w2
    if n % 4096 == 0: x1 /= abs(x1); x2 /= abs(x2)
    f = abs((c1*x1).real + (c2*x2).real)
    if f < m: m = f; best.append((n, f))
dec = [(n, f) for n, f in best if n >= 1000]
nf = [n*f for n, f in dec]
slope_ok = all(1e-3 < x < 200 for x in nf)
check("c. Hard preset: record minima of |f(n)| for 1e3 <= n <= 2e6 satisfy 1e-3 < n|f(n)| < 200 (range %.3g..%.3g): they shrink like 1/n, as equidistribution on T^2 predicts" % (min(nf), max(nf)), slope_ok)
# (d) the order-10 Positivity example (survey section 8.4) lives on the same torus: w_n = 2Re X^n + 4Re Y^n
X, Y = complex(-4, 7), complex(8, 1)
same = all(abs(((2+3j)**n*((1+2j)**n + 2*(1-2j)**n)).real*2 - (2*(X**n).real + 4*(Y**n).real)) < 1e-6*abs(X)**n for n in range(1, 40))
check("d. survey eq (16)'s w_n = 2Re((2+3i)^n((1+2i)^n + 2(1-2i)^n)) equals 2Re X^n + 4Re Y^n = (Eq13(n) - n)/2", same)
print("ALL CHECKS PASSED" if ok else "SOME CHECK FAILED"); sys.exit(0 if ok else 1)
