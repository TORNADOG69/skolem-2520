#!/usr/bin/env python3
"""Self-tests of claimB.py machinery: fast path vs direct, combine vs brute force, negative controls."""
import sys, random, json
sys.path.insert(0, '/tmp/break13')
import claimB as B
from math import gcd

rnd = random.Random(7)

# 1. fast path vs direct zero sets
nt = 0
for _ in range(60):
    z1 = (rnd.randint(-60, 60), rnd.randint(-60, 60)); z2 = (rnd.randint(-60, 60), rnd.randint(-60, 60))
    m = rnd.choice([13, 17, 29, 37, 41, 61, 73, 97, 101, 113, 181, 197, 257])
    a = B.zero_set(z1, z2, m, direct_limit=10**9)
    b = B.zero_set(z1, z2, m, direct_limit=0)
    if gcd(m, a[1]) == 1:
        assert a[3] == b[3], (z1, z2, m); nt += 1
    # spot-check against exact u mod m
    mu, lam, P, S, _ = a
    for n in range(mu, mu + 3*P, max(1, P//50)):
        assert ((B.u_mod(n, z1, z2, m) == 0) == ((n % P) in S)), (z1, z2, m, n)
print('fast-vs-direct ok', nt)

# 2. combine vs brute force on small-period moduli
def brute(z1, z2, mods, limit):
    for n in range(limit):
        if all(B.u_mod(n, z1, z2, m) == 0 for m in mods): return n
    return None

agree = 0; sat = 0
small = [3, 4, 5, 8, 9, 13, 16, 17, 25, 27, 29, 32, 7, 11, 49, 125]
for _ in range(400):
    z1 = (rnd.randint(-30, 30), rnd.randint(-30, 30)); z2 = (rnd.randint(-30, 30), rnd.randint(-30, 30))
    mods = rnd.sample(small, rnd.randint(1, 4))
    cons = []; M0 = 0; Lf = 1
    for m in mods:
        mu, lam, P, S, _ = B.zero_set(z1, z2, m)
        cons.append((P, S)); M0 = max(M0, mu); Lf = B.lcm(Lf, P)
    if Lf > 3*10**5: continue
    st, _ = B.combine(cons)
    pre = [n for n in range(M0) if all(B.u_mod(n, z1, z2, m) == 0 for m in mods)]
    mine_sat = (st != 'empty') or bool(pre)
    bf = brute(z1, z2, mods, M0 + Lf)
    assert mine_sat == (bf is not None), (z1, z2, mods, st, pre, bf)
    agree += 1; sat += mine_sat
print('combine-vs-brute agree', agree, 'satisfiable', sat)

# 3. negative control on real rows: drop one modulus; where verifier says nonempty, brute-force a witness
rows = [json.loads(l) for l in open(sys.argv[1])]
cert = [r for r in rows if r[3] and len(r[3]) >= 2]
found = 0; tried = 0; confirmed = 0
for r in rnd.sample(cert, 150):
    N, z1, z2, mods = r; z1 = tuple(z1); z2 = tuple(z2)
    drop = rnd.randrange(len(mods)); sub = mods[:drop] + mods[drop+1:]
    rr = B.verify_row([N, list(z1), list(z2), sub]); tried += 1
    if rr[0] == 'CERT_FAIL':
        found += 1
        w = brute(z1, z2, sub, 200000)
        if w is not None: confirmed += 1
print('negative control: dropped-one certs tried', tried, 'reported broken', found, 'witness found by brute force <2e5', confirmed)
