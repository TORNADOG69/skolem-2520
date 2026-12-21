#!/usr/bin/env python3
"""Checker for: the Hard preset u(n) = n + 2Re((4+i)X^n) + 68Re(Y^n), X=-4+7i, Y=8+i,
is uniformly distributed modulo every m (each residue class has density exactly 1/m),
so no congruence can ever rule out a zero.  Standard library only.  Run: python3 -I <this file> [MMAX]   (default MMAX=150, ~1 min; 400 takes ~10 min)"""
import math, sys
from functools import reduce

def gmul(a, b, m): return ((a[0]*b[0]-a[1]*b[1]) % m, (a[0]*b[1]+a[1]*b[0]) % m)
def gpow(a, e, m):
    r = (1 % m, 0); a = (a[0] % m, a[1] % m)
    while e:
        if e & 1: r = gmul(r, a, m)
        a = gmul(a, a, m); e >>= 1
    return r
X, Y = (-4, 7), (8, 1)
Xb, Yb = (-4, -7), (8, -1)
def u_mod(n, m):
    a = gmul((4, 1), gpow(X, n, m), m); b = gpow(Y, n, m)
    return (n + 2*a[0] + 68*b[0]) % m
def u_exact(n):
    x = complex(1, 0); a = (1, 0); b = (1, 0)
    a = gpow(X, n, 10**(3*n+10)); b = gpow(Y, n, 10**(3*n+10))
    M = 10**(3*n+10)
    def s(v): return v if v < M//2 else v - M
    A = (4*s(a[0]) - s(a[1]))           # Re((4+i)(a0+i a1)) = 4a0 - a1
    return n + 2*A + 68*s(b[0])
def v2g(z):
    a, b = z; c = 0
    while a % 2 == 0 and b % 2 == 0 and (a or b): a //= 2; b //= 2; c += 1
    # remaining: if a,b both odd -> one more factor of (1+i), valuation +1/2
    return c + (0.5 if (a % 2 == 1 and b % 2 == 1) else 0)
def primes(N):
    s = bytearray([1])*(N+1); s[0:2] = b'\x00\x00'
    for i in range(2, int(N**0.5)+1):
        if s[i]: s[i*i::i] = bytearray(len(s[i*i::i]))
    return [i for i in range(N+1) if s[i]]
ok = True
def check(name, cond):
    global ok
    print(("ok   " if cond else "FAIL ") + name); ok &= bool(cond)

# 1. the sequence
first = [u_exact(n) for n in range(6)]
check("1. u(0..5) = %s" % first, first[:3] == [76, 499, 4134])
rec_ok = all(u_mod(n, 10**40) == u_exact(n) % 10**40 for n in range(40))
check("1b. modular evaluator agrees with exact values for n < 40", rec_ok)

# 2. the prime 2: u is a 2-adic isometric bijection
vals = {}
for a, nm in ((X, 'X'), (Xb, 'Xbar'), (Y, 'Y'), (Yb, 'Ybar')):
    z = gpow(a, 4, 10**12); z = (z[0] if z[0] < 5*10**11 else z[0]-10**12, z[1] if z[1] < 5*10**11 else z[1]-10**12)
    vals[nm] = v2g((z[0]-1, z[1]))
check("2a. v_2(alpha^4 - 1) = %s, all >= 3" % vals, min(vals.values()) >= 3)
perm = [u_exact(r) % 4 for r in range(4)]
check("2b. u(0),u(1),u(2),u(3) mod 4 = %s is a permutation" % perm, sorted(perm) == [0, 1, 2, 3])
check("2c. u(n) == n mod 2 for n < 64", all((u_mod(n, 2) - n) % 2 == 0 for n in range(64)))
iso = all(math.gcd(u_mod(n + d, 2**70) - u_mod(n, 2**70), 2**70) == math.gcd(d, 2**70)
          for n in range(0, 200, 7) for d in (4, 8, 12, 20, 48, 2**20*3, 2**33*5))
check("2d. spot check: v_2(u(n+d)-u(n)) = v_2(d) for 4 | d", iso)

# 3. odd primes p not dividing 65: alpha^T == 1 mod p with T = p-1 (p = 1 mod 4) or p^2-1 (p = 3 mod 4)
bad = []
for p in primes(3000):
    if p in (2, 5, 13): continue
    T = p - 1 if p % 4 == 1 else p*p - 1
    for a in (X, Xb, Y, Yb):
        if gpow(a, T, p) != (1, 0): bad.append(p)
    if any(q >= p for q in primes(T) if T % q == 0): bad.append(('T has prime factor >= p', p))
check("3. odd p < 3000, p != 5,13: alpha^T_p == 1 mod p and every prime factor of T_p is < p", not bad)

# 4. the primes 5 and 13: reduction to H_p with two unit roots
def emb(z, i_img, m): return (z[0] + z[1]*i_img) % m
for p, i_img, kill, keep, T in ((5, 2, (2, -1), [((4, -1), Xb), ((34, 0), Yb)], 4),
                                 (13, 8, (3, -2), [((4, -1), Xb), ((34, 0), Y)], 12)):
    m = p**30
    # lift i_img to a square root of -1 mod p^30
    r = i_img
    for _ in range(8): r = (r - (r*r + 1)*pow(2*r, -1, m)) % m
    killok = emb(kill, r, p) == 0
    units = all(emb(a, r, p) != 0 for _, a in keep)
    Tok = all(pow(emb(a, r, p), T, p) == 1 for _, a in keep)
    red = True
    for n in range(30, 90):
        H = (n + sum(emb(c, r, m)*pow(emb(a, r, m), n, m) for c, a in keep)) % m
        red &= (H == u_mod(n, m))
    check("4. p=%d: the killed prime maps to 0, kept roots are units of order | %d, u(n) == H_p(n) mod p^30 for 30<=n<90" % (p, T),
          killok and units and Tok and red)

# 5. exact equidistribution: every residue class mod m has exactly L/m members in one period, m <= 400
def period(m):
    L = 1
    for p in primes(m):
        k = 0; mm = m
        while mm % p == 0: mm //= p; k += 1
        if not k: continue
        if p == 2: P = 2**k
        else: P = (4 if p == 5 else 12 if p == 13 else (p-1 if p % 4 == 1 else p*p-1)) * p**k
        L = L*P // math.gcd(L, P)
    return L
fails = []; maxL = 0
MMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 150
for m in range(2, MMAX + 1):
    L = period(m); maxL = max(maxL, L)
    n0 = 64                      # past the pre-period at 5 and 13 (k <= 3 here)
    cnt = [0]*m
    a = gpow(X, n0, m); b = gpow(Y, n0, m)
    for n in range(n0, n0 + L):
        t = gmul((4, 1), a, m)
        cnt[(n + 2*t[0] + 68*b[0]) % m] += 1
        a = gmul(a, X, m); b = gmul(b, Y, m)
    # periodicity check
    if u_mod(n0 + L, m) != u_mod(n0, m) or u_mod(n0 + L + 1, m) != u_mod(n0 + 1, m): fails.append(('period', m))
    if any(c != L // m for c in cnt) or L % m: fails.append(m)
check("5. for every 2 <= m <= %d,"%MMAX + " each residue mod m has exactly L/m members per period (largest L = %d)" % maxL, not fails)

# 6. the unique profinite zero: build n with m | u(n) for m = prod_{p<100} p^25 by climbing primes in order
P = primes(100)
K = 25
def Tp(p): return 4 if p == 5 else 12 if p == 13 else (p-1 if p % 4 == 1 else p*p-1)
need = {p: K for p in P}
for p in P:
    if p == 2: continue
    T = Tp(p)
    for q in primes(T):
        if T % q == 0:
            e = 0; t = T
            while t % q == 0: t //= q; e += 1
            need[q] = max(need.get(q, 0), e)
def crt(pairs):
    n, M = 0, 1
    for a, m in pairs:
        g = math.gcd(M, m); assert (a - n) % g == 0
        l = M // g * m; n = (n + (a - n) // g * pow(M // g, -1, m // g) % (m // g) * M) % l; M = l
    return n, M
res = {}                         # res[q] = n mod q^need[q]
# 2-adic component: unique class, found digit by digit
z = 0
for k in range(1, need[2] + 1):
    c = [z + e*2**(k-1) for e in (0, 1)] if k > 1 else [0, 1]
    c = [s for s in c if u_mod(s, 2**k) == 0]
    assert len(c) == 1; z = c[0]
res[2] = z
for q in sorted(need):
    if q == 2: continue
    if q not in P:               # unconstrained prime, any residue
        res[q] = 0; continue
    T = Tp(q)
    # residue of n mod T from already fixed components
    mods = [(res[r], r**need[r]) for r in res]
    n0, M0 = crt(mods)
    assert M0 % T == 0
    rT = n0 % T
    # find t mod q^need with u(rT + T t + big) == 0 mod q^need ; use n = base + T*t, base chosen > need
    base = rT + T * 1000
    mod = q**need[q]
    t = 0
    for k in range(1, need[q] + 1):
        found = [s for s in (t + e*q**(k-1) for e in range(q)) if u_mod(base + T*s, q**k) == 0]
        assert len(found) == 1, (q, k, found); t = found[0]
    res[q] = (base + T*t) % mod
pairs = [(res[q], q**need[q]) for q in res]
n, M = crt(pairs)
n += M                            # make n large (past the 5 and 13 pre-period)
m = 1
for p in P: m *= p**K
check("6. explicit n (%d digits) with prod_{p<100} p^25 | u(n); 2-adic zero = %d mod 2^%d" % (len(str(n)), res[2] % 2**12, 12),
      u_mod(n, m) == 0)

# 7. Theorem G: a*n + sum_j 2Re(c_j z_j^n) over Z[i] is equidistributed mod every m coprime to a.
#    Random instances (units, non-units at 2, split and inert primes dividing roots), plus Eq 13.
import random
random.seed(20261221)
def periodG(m):
    L = 1
    for p in primes(m):
        k = 0; mm = m
        while mm % p == 0: mm //= p; k += 1
        if not k: continue
        P = 2**k if p == 2 else (p-1 if p % 4 == 1 else p*p-1) * p**k
        L = L*P // math.gcd(L, P)
    return L
def uniform_G(a, terms, m, n0=80):
    L = periodG(m); cnt = [0]*m
    pw = [gpow(z, n0, m) for _, z in terms]
    for n in range(n0, n0 + L):
        s = a*n
        for j, (c, z) in enumerate(terms):
            s += 2*gmul(c, pw[j], m)[0]; pw[j] = gmul(pw[j], z, m)
        cnt[s % m] += 1
    return all(x == L // m for x in cnt)
instances = [(1, [((2, 0), (-4, 7)), ((4, 0), (8, 1))])]          # Eq 13 itself
while len(instances) < 25:
    a = random.choice([1, -1, 1, 3, 5, 2, 7, 15])
    terms = [((random.randint(-9, 9), random.randint(-9, 9)), (random.randint(-12, 12), random.randint(-12, 12)))
             for _ in range(random.randint(1, 3))]
    terms.append(((random.randint(1, 5), 0), random.choice([(3, 0), (1, 1), (2, 2), (5, 0), (2, -1)])))  # inert / ramified / split-divisible roots
    instances.append((a, terms))
badG = []
for a, terms in instances:
    for m in range(2, 41):
        if math.gcd(m, a) != 1: continue
        if not uniform_G(a, terms, m): badG.append((a, terms, m))
check("7. Theorem G: Eq 13 and 24 random instances are exactly equidistributed mod every m <= 40 coprime to a", not badG)
# negative control: m sharing a factor with a can fail
ctrl = [(a, t) for a, t in instances if a % 3 == 0]
fails_when_shared = any(not uniform_G(a, t, 3) for a, t in ctrl) if ctrl else True
check("7b. negative control: with 3 | a, some instance is not equidistributed mod 3", fails_when_shared)

print("ALL CHECKS PASSED" if ok else "SOME CHECK FAILED"); sys.exit(0 if ok else 1)
