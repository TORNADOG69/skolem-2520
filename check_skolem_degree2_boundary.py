#!/usr/bin/env python3
"""Section 13 of the write-up, part 2: the exact boundary against Theorem G.

u(n) = P(n) + sum_j 2Re(c_j z_j^n), P in Z[x], z_j, c_j in Z[i].
 1. Hermite: a polynomial of degree d >= 2 is never a permutation of F_p when d | p - 1
    and p does not divide its leading coefficient (exhaustive on random cases).
 2. Theorem 13.6, "only if" half: for every P other than +-n + d, some exponential part
    gives a congruence certificate.  We build it as in the proof and verify u(n) != 0 mod m
    over a full period found by cycle detection, plus u(n) != 0 exactly for n < 60.
    (a = +-2 uses the mod-8 certificates found by exhaustive search, re-checked here.)
 3. Theorem 13.6, "if" half: for P = +-n + d, every m <= 60 has zeros (Theorem G, PR #35, proves it
    for m prime to the norms; the other m are only checked here).
 4. Theorem 13.5: if P is a bijection of Z_p (here P = n + p*Q(n)), every branch
    n = r mod T_p hits every residue mod p^2; P = n^2 misses about half.
 5. Theorem 13.4 (one prime alone, n^2 + n sweep): counts the rows of
    degree2_sweep_n2_plus_n_norm3000.jsonl settled by one odd prime q < 400 alone (expect 23).
Pure Python 3, about 1-2 minutes.
"""
import json, math, random, sys
def gm(a, b, m): return ((a[0]*b[0]-a[1]*b[1]) % m, (a[0]*b[1]+a[1]*b[0]) % m)
def isprime(x): return x > 1 and all(x % d for d in range(2, int(x**.5)+1))
def Pv(P, n, m): return sum(c*pow(n, k, m) for k, c in enumerate(P)) % m
def zero_mod(P, terms, m, maxsteps=10**6):
    """does some n >= 0 have m | u(n)?  terms = [(c, z)].  State (n mod m, z_j^n mod m) is
    eventually periodic; we scan until the state repeats."""
    ws = [(1 % m, 0)]*len(terms); seen = set(); n = 0
    while True:
        st = (n % m, tuple(ws))
        if st in seen: return False
        seen.add(st)
        v = (Pv(P, n, m) + sum(2*gm(c, w, m)[0] for (c, z), w in zip(terms, ws))) % m
        if v == 0: return True
        ws = [gm(w, z, m) for (c, z), w in zip(terms, ws)]; n += 1
        assert n < maxsteps
def exact_zero(P, terms, N=60):
    ws = [(1, 0)]*len(terms)
    for n in range(N):
        if sum(c*n**k for k, c in enumerate(P)) + sum(2*(c[0]*w[0]-c[1]*w[1]) for (c, z), w in zip(terms, ws)) == 0: return True
        ws = [(w[0]*z[0]-w[1]*z[1], w[0]*z[1]+w[1]*z[0]) for (c, z), w in zip(terms, ws)]
    return False
rng = random.Random(20261223); fails = 0

# 1. Hermite
bad = 0; tested = 0
for _ in range(300):
    d = rng.randint(2, 5); P = [rng.randint(-20, 20) for _ in range(d)] + [rng.choice([1, -1, 2, 3, -5, 7])]
    for p in [q for q in range(3, 200) if isprime(q) and (q-1) % d == 0 and P[-1] % q]:
        tested += 1; bad += len({Pv(P, x, p) for x in range(p)}) == p
print('1. Hermite: nonlinear P that permute F_p with d | p-1:', bad, 'of', tested); fails += bad != 0

# 2. construction of certificates for every P other than +-n + d
MOD8 = {(2, 0): ((-2, -3), (-3, -3)), (2, 2): ((-2, -3), (-3, -3)), (2, 4): ((-2, -3), (-3, -2)), (2, 6): ((-2, -3), (-2, -3))}
def construct(P):
    """return (m, terms) with no zero mod m, following the proof of Theorem 13.6."""
    d = max(k for k, c in enumerate(P) if c) if any(P) else 0
    if d >= 2:
        p = next(q for q in range(3, 10**4) if isprime(q) and (q-1) % d == 0 and P[d] % q)
        V = {Pv(P, x, p) for x in range(p)}; v = next(x for x in range(p) if x not in V)
        k = ((-v)*pow(2, -1, p) - 1) % p                     # 2k + 2 = -v mod p
        return p, [((k, 0), (1+p, 0)), ((1, 0), (1, p))]      # z = 1 mod p, so E = 2k + 2 mod p
    a, dd = (P[1] if len(P) > 1 else 0), P[0]
    assert abs(a) != 1
    if a == 0 or any(a % q == 0 for q in range(3, abs(a)+1, 2) if isprime(q)):
        p = 3 if a == 0 else next(q for q in range(3, abs(a)+1, 2) if isprime(q) and a % q == 0)
        k = ((-dd + 1)*pow(2, -1, p) - 1) % p                # u = d + 2k + 2 = 1 mod p
        return p, [((k, 0), (1+p, 0)), ((1, 0), (1, p))]
    j = (abs(a) & -abs(a)).bit_length() - 1                  # a = +-2^j
    if dd % 2: return 2, [((1, 0), (3, 2)), ((1, 0), (1, 2))]      # u = d mod 2, odd
    if j >= 2:
        M = 2**(j+1); s = ((2 - dd) // 2) % M                 # d + 2s = 2 mod 2^(j+1), and 2 is not 0 or 2^j
        return M, [((s, 0), (1+2*M, 0)), ((M, 0), (1, 2*M))]
    key = (2, dd % 8) if a == 2 else None
    if a == -2:                                               # u(n) for a=-2 is minus u for a=2, d -> -d, c -> -c
        z, c = MOD8[(2, (-dd) % 8)]; return 8, [((-c[0], -c[1]), z), ((8, 0), (1, 16))]
    z, c = MOD8[key]; return 8, [(c, z), ((8, 0), (1, 16))]
cases = 0; badc = 0
for _ in range(400):
    kind = rng.choice(['quad', 'cubic', 'quartic', 'quintic', 'lin', 'const'])
    if kind == 'lin':
        a = rng.choice([0, 2, -2, 3, -3, 4, -4, 6, 8, -8, 9, 10, 12, 16, 25, -32, 15, 22])
        P = [rng.randint(-60, 60), a]
        if a == 0: P = [P[0]]
    elif kind == 'const': P = [rng.randint(-60, 60)]
    else:
        d = {'quad': 2, 'cubic': 3, 'quartic': 4, 'quintic': 5}[kind]
        P = [rng.randint(-30, 30) for _ in range(d)] + [rng.choice([1, -1, 2, -3, 4, 6, 7])]
    m, terms = construct(P); cases += 1
    if zero_mod(P, terms, m) or exact_zero(P, terms): badc += 1; print('   construction failed', P, m, terms)
print('2. Theorem 13.6 construction: certificate built and verified for', cases - badc, 'of', cases, 'random P'); fails += badc != 0

# 3. linear +-n + d: zeros mod every m <= 60 for random exponential parts (Theorem G)
badg = 0
for _ in range(60):
    P = [rng.randint(-50, 50), rng.choice([1, -1])]
    terms = []
    for _ in range(2):
        terms.append(((rng.randint(-9, 9), rng.randint(-9, 9)), (rng.randint(-15, 15), rng.randint(-15, 15))))
    for m in range(2, 61):
        if not zero_mod(P, terms, m): badg += 1; print('   +-n + d without zero mod', m, P, terms); break
print('3. +-n + d has zeros mod every m <= 60 (norms even or odd, shared primes allowed): failures', badg); fails += badg != 0

# 4. Theorem 13.5 on branches
def order(z, m):
    k, w = 1, z
    while w != (1 % m, 0): w = gm(w, z, m); k += 1
    return k
bad4 = 0; contrast = []
for p in (7, 11, 13, 17):
    z = (2, 1) if p != 5 else (3, 2)
    for P, name in (([0, 1, p], 'n + p n^2'), ([3, 1, 0, p], 'n + p n^3 + 3'), ([0, 0, 1], 'n^2')):
        zq = (z[0] % (p*p), z[1] % (p*p)); T = order((z[0] % p, z[1] % p), p)
        cover = []
        for r in range(T):
            vals = set(); w = (1, 0)
            for _ in range(r): w = gm(w, zq, p*p)
            step = (1, 0)
            for _ in range(T): step = gm(step, zq, p*p)
            for t in range(p*p*order(step, p*p) if step != (1, 0) else p*p):
                n = r + T*t
                vals.add((Pv(P, n, p*p) + 2*w[0]) % (p*p)); w = gm(w, step, p*p)
            cover.append(len(vals))
        full = all(c == p*p for c in cover)
        if name != 'n^2': bad4 += not full
        else: contrast.append((p, min(cover), p*p))
print('4. Theorem 13.5: bijective P hit every residue mod p^2 on every branch: failures', bad4, '; n^2 per-branch value counts (p, min, p^2):', contrast)
fails += bad4 != 0

# 5. one prime alone on the n^2 + n sweep
try:
    rows = [json.loads(l) for l in open('degree2_sweep_n2_plus_n_norm3000.jsonl')]
    primes = [q for q in range(3, 400) if isprime(q)]; single = 0
    for N, z1, z2, mods in rows:
        if not mods: continue
        for q in primes:
            if N % q == 0: continue
            sq = {(x*x) % q for x in range(q)}; w1 = w2 = (1, 0); ok = True
            a1 = (z1[0] % q, z1[1] % q); a2 = (z2[0] % q, z2[1] % q)
            while True:
                if (1 - 4*(2*w1[0] + 2*w2[0])) % q in sq: ok = False; break
                w1 = gm(w1, a1, q); w2 = gm(w2, a2, q)
                if w1 == (1, 0) and w2 == (1, 0): break
            if ok: single += 1; break
    print('5. Theorem 13.4: sweep rows settled by one odd prime below 400 alone:', single, 'of', sum(1 for r in rows if r[3]))
    fails += single != 23
except FileNotFoundError:
    print('5. skipped (sweep file not found)')
# 6. Theorem 13.10: n^2 + n + 2Re(z1^n) + 2Re(z2^n) with z1 = z2 = 1 mod p
rng6 = random.Random(3); bad6 = 0
for p in (3, 5, 7, 11, 13):
    for _ in range(600):
        g1 = (rng6.randint(-20, 20), rng6.randint(-20, 20)); g2 = (rng6.randint(-20, 20), rng6.randint(-20, 20))
        z1 = (1 + p*g1[0], p*g1[1]); z2 = (1 + p*g2[0], p*g2[1]); t = g1[0] + g2[0]
        safe = (t % p != 2) if p in (3, 5) else pow((-15) % p, (p-1)//2, p) == p - 1
        if not safe: continue
        mm = p*p if p in (3, 5) else p; w1 = w2 = (1, 0)
        for n in range(4*p*mm):
            if (n*n + n + 2*w1[0] + 2*w2[0]) % mm == 0: bad6 += 1; break
            w1 = gm(w1, z1, mm); w2 = gm(w2, z2, mm)
print('6. Theorem 13.10 (z = 1 mod p; p = 3, 5 mod p^2 when t != 2; p = 7, 11, 13 mod p): safe cases with a zero:', bad6)
fails += bad6 != 0
print('ALL PASS' if fails == 0 else f'{fails} FAILURES'); sys.exit(1 if fails else 0)
