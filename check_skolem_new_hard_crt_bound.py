#!/usr/bin/env python3
"""Checker for the new hard preset u(n) = n + 2Re((4+i)X^n) + 68Re(Y^n), X = -4+7i, Y = 8+i.

Pins the residue of any zero at every prime p < P, combines them by CRT, and
reports the least nonnegative residue c: no zero lies in [0, c).
Usage: python3 -I check_skolem_new_hard_crt_bound.py [P]   (default P = 10**6, about 10 s; needs gmpy2)
"""
import sys, math, time, hashlib, random
from array import array
import gmpy2
from gmpy2 import mpz

P = int(sys.argv[1]) if len(sys.argv) > 1 else 10**6
X, Y, C = (-4, 7), (8, 1), (4, 1)

def gmul(a, b, M): return ((a[0]*b[0] - a[1]*b[1]) % M, (a[0]*b[1] + a[1]*b[0]) % M)
def gpow(a, n, M):
    r = (1, 0)
    while n:
        if n & 1: r = gmul(r, a, M)
        a = gmul(a, a, M); n >>= 1
    return r
def u(n, M):
    return (n + 2*gmul(C, gpow(X, n, M), M)[0] + 68*gpow(Y, n, M)[0]) % M
def uex(n):
    def m(a, b): return (a[0]*b[0] - a[1]*b[1], a[0]*b[1] + a[1]*b[0])
    x = y = (1, 0)
    for _ in range(n): x, y = m(x, X), m(y, Y)
    return n + 2*m(C, x)[0] + 68*y[0]
def v(x, p):
    if x == 0: return 10**9
    c = 0
    while x % p == 0: x //= p; c += 1
    return c
def gv(a, p): return min(v(a[0], p), v(a[1], p))
def gp_exact(a, n):
    r = (1, 0)
    for _ in range(n): r = (r[0]*a[0] - r[1]*a[1], r[0]*a[1] + r[1]*a[0])
    return r

t0 = time.time()
# 1. preset and small n
assert [uex(n) for n in range(6)] == [76, 499, 4134, 37393, 228720, 1799543]
assert all(uex(n) != 0 for n in range(64))
print("1. preset terms match; u(n) != 0 for 0 <= n < 64 (exact): ok")

# 2. The prime 2: u mod 16 has period 16 and vanishes only on n = 4 mod 16;
#    on n = 4 + 16m the map m -> u is a 2-adic dilation by exactly 16.
X4, Y4 = gp_exact(X, 4), gp_exact(Y, 4)
assert gv((X4[0]-1, X4[1]), 2) == 4 and gv((Y4[0]-1, Y4[1]), 2) == 5
X16, Y16 = gp_exact(X, 16), gp_exact(Y, 16)
assert gv((X16[0]-1, X16[1]), 2) == 6 and gv((Y16[0]-1, Y16[1]), 2) == 7
assert [r for r in range(16) if u(r + 16*7, 16) == 0] == [4]
print("2. v2(X^4-1)=4, v2(Y^4-1)=5, v2(X^16-1)=6, v2(Y^16-1)=7; u = 0 mod 16 only on n = 4 mod 16: ok")

# 3. Odd p outside {5,13}: X, Y are p-units, X^g = Y^g = 1 mod p for g = p-1 (p = 1 mod 4) or p^2-1 (p = 3 mod 4),
#    so on each class n = r mod g the map n -> u(n) has v_p(u(n)-u(n')) = v_p(n-n') (dilation, slope = 1 mod p).
#    p = 5, 13: same with H_p of PR #11 in place of u (u = H_p mod p^n). Spot-check the slope on random data.
random.seed(7)
for p in [3, 7, 11, 17, 19, 23, 29, 31, 37, 41, 43, 97, 101, 103]:
    g = p - 1 if p % 4 == 1 else p*p - 1
    assert gpow(X, g, p) == (1, 0) and gpow(Y, g, p) == (1, 0)
    for _ in range(20):
        n = random.randrange(100, 10**6); d = random.randrange(1, p**3)
        M = p**6
        assert v((u(n + g*d, M) - u(n, M)) % M, p) == min(v(d, p), 6)
print("3. dilation lemma spot-checked at odd primes up to 103: ok")

# 4. Local zero nu_p mod p^e at every prime, recursively (n mod g_p comes from smaller primes).
L = P + 2
spf = array('i', range(L + 1))
for i in range(2, int(L**0.5) + 1):
    if spf[i] == i:
        for j in range(i*i, L + 1, i):
            if spf[j] == j: spf[j] = i
def fac(n, d):
    while n > 1:
        q = spf[n]; c = 0
        while n % q == 0: n //= q; c += 1
        d[q] = d.get(q, 0) + c
    return d
def gexp(q):
    if q == 2: return {}
    d = fac(q - 1, {})
    if q % 4 == 3: fac(q + 1, d)
    return d
cache = {}
BIG = 10**4
def nu(q, e):
    if q in cache and cache[q][0] >= e: return cache[q][1] % q**e
    if q == 2:
        m = 0
        for j in range(max(0, e - 4)):
            hits = [b for b in (0, 1) if u(4 + 16*(m + (b << j)) + BIG*2**e, 2**(5 + j)) == 0]
            assert len(hits) == 1
            m += hits[0] << j
        res = (4 + 16*m) % 2**e
        cache[q] = (e, res); return res
    r, gm = 0, 1
    for qq, a in gexp(q).items():
        val, mod = nu(qq, a), qq**a
        t = ((val - r)*pow(gm, -1, mod)) % mod; r += gm*t; gm *= mod
    def n_of(t, mod): return r + gm*(((t - r)*pow(gm, -1, mod)) % mod) + gm*mod*BIG
    t = 0
    for j in range(1, e + 1):
        mod = q**j
        val = u(n_of(t, mod), mod)
        assert val % q**(j - 1) == 0
        t += ((-(val // q**(j - 1))) % q) * q**(j - 1)
        assert u(n_of(t, mod), mod) == 0
    cache[q] = (e, t); return t

primes = [p for p in range(2, P + 1) if spf[p] == p]
mods, res = [], []
for p in primes:
    e = 1
    while p < 1000 and p**(e + 1) <= 10**6: e += 1
    mods.append(mpz(p**e)); res.append(mpz(nu(p, e) % p**e))
hits = [p for p, r in zip(primes, res) if r % p == 0]
print(f"4. local zeros pinned at all {len(primes)} primes below {P}; primes that can divide a zero: {hits}")
print("   zeta5 mod 5^30 =", nu(5, 30), " zeta13 mod 13^20 =", nu(13, 20), "(must match PR #11)")
assert nu(5, 30) == 101318392550119222959 and nu(13, 20) == 18125943865830721381688

# 5. CRT
def crt(rs, ms):
    if len(ms) == 1: return rs[0], ms[0]
    h = len(ms) // 2
    r1, m1 = crt(rs[:h], ms[:h]); r2, m2 = crt(rs[h:], ms[h:])
    return r1 + m1*(((r2 - r1)*gmpy2.invert(m1, m2)) % m2), m1*m2
c, Q = crt(res, mods)
assert c >= 64
print(f"5. every zero n >= 64 is = c mod Q with log10 Q = {float(gmpy2.log10(Q)):.3f}, log10 c = {float(gmpy2.log10(c)):.3f}")
print("   sha256(decimal c) =", hashlib.sha256(gmpy2.digits(c).encode()).hexdigest())

# 6. Independent spot check: u(c) = 0 mod each p^e (exponent reduced by the period, kept large).
random.seed(1)
for i in list(range(40)) + random.sample(range(len(primes)), 60):
    p, m = primes[i], int(mods[i])
    per = 4*m if p == 2 else ((p - 1) if p % 4 == 1 else (p*p - 1))*m
    assert u(int(c % per) + 10*per, m) == 0
print("6. u(c) = 0 mod p^e at 100 sampled prime powers: ok")
print(f"All checks passed. No zero of the preset lies in [0, c), c ~ 10^{float(gmpy2.log10(c)):.0f}. ({time.time()-t0:.1f} s)")
