#!/usr/bin/env python3
"""Adversarial check of Claim A (Theorem 13.3). Own code, exact big integers."""
import random, sys

def gmul(a, b):
    return (a[0]*b[0]-a[1]*b[1], a[0]*b[1]+a[1]*b[0])

def gpow_mod(z, n, m):
    r = (1 % m, 0); b = (z[0] % m, z[1] % m)
    while n:
        if n & 1:
            r = gmul(r, b); r = (r[0] % m, r[1] % m)
        b = gmul(b, b); b = (b[0] % m, b[1] % m); n >>= 1
    return r

def u_mod(n, z1, c1, z2, c2, m):
    # u(n) = n^2 + 2Re(c1 z1^n) + 2Re(c2 z2^n) mod m
    p1 = gmul(c1, gpow_mod(z1, n, m)); p2 = gmul(c2, gpow_mod(z2, n, m))
    return (n*n + 2*p1[0] + 2*p2[0]) % m

def u_exact_list(N, z1, c1, z2, c2):
    out = []; w1 = (1, 0); w2 = (1, 0)
    for n in range(N):
        p1 = gmul(c1, w1); p2 = gmul(c2, w2)
        out.append(n*n + 2*p1[0] + 2*p2[0])
        w1 = gmul(w1, z1); w2 = gmul(w2, z2)
    return out

def predicted_safe(g1, c1, g2, c2):
    s = c1[0] + c2[0]
    cg1 = gmul(c1, g1); cg2 = gmul(c2, g2)
    t = cg1[0] + cg2[0]
    bad = {0, 8, (14 + 8*t) % 16}
    return (s % 16) not in bad, s, t

def period_bound():
    # u mod 32 depends on n mod 32 and z^n mod 32. z = 1+4g: (1+4g)^8 = 1 mod 32
    # ((1+4g)^2 = 1+8g+16g^2 = 1 mod 8 ... ) we do not rely on this: we scan 2*lcm
    # of a verified period instead (computed below).
    return None

def verified_period(z, m):
    # smallest k>0 with z^k = 1 mod m (z unit mod m since N(z) odd)
    w = (z[0] % m, z[1] % m); k = 1
    while w != (1 % m, 0):
        w = gmul(w, z); w = (w[0] % m, w[1] % m); k += 1
        if k > 10**6: raise RuntimeError
    return k

from math import gcd
def lcm(a, b): return a*b//gcd(a, b)

def check(g1, c1, g2, c2, exact_n=200):
    z1 = (1+4*g1[0], 4*g1[1]); z2 = (1+4*g2[0], 4*g2[1])
    safe, s, t = predicted_safe(g1, c1, g2, c2)
    # full period of u mod 64 (covers mod 32): n^2 mod 64 has period 32; z^n mod 64 period k
    P = lcm(64, lcm(verified_period(z1, 64), verified_period(z2, 64)))
    hits32 = [n for n in range(P) if u_mod(n, z1, c1, z2, c2, 32) == 0]
    hits64 = [n for n in range(P) if u_mod(n, z1, c1, z2, c2, 64) == 0]
    # formula check u(2m) mod 32 = 4m^2+2s+16mt
    for mm in range(P//2 + 1):
        if u_mod(2*mm, z1, c1, z2, c2, 32) != (4*mm*mm + 2*s + 16*mm*t) % 32:
            return ('FORMULA_FAIL', g1, c1, g2, c2, mm)
    for n in range(1, P, 2):
        if u_mod(n, z1, c1, z2, c2, 2) != 1:
            return ('ODD_FAIL', g1, c1, g2, c2, n)
    if safe and hits32:
        return ('SAFE_BUT_HIT', g1, c1, g2, c2, hits32[:5])
    if not safe and not hits32:
        return ('UNSAFE_NO_HIT', g1, c1, g2, c2)
    if safe and exact_n:
        us = u_exact_list(exact_n, z1, c1, z2, c2)
        z = [n for n, v in enumerate(us) if v == 0]
        if z: return ('SAFE_EXACT_ZERO', g1, c1, g2, c2, z)
        # cross-check modular routine against exact integers
        for n in range(0, exact_n, 7):
            if us[n] % 32 != u_mod(n, z1, c1, z2, c2, 32):
                return ('MODCHK_FAIL', n)
    return ('ok', safe, len(hits32), len(hits64))

def main():
    rnd = random.Random(int(sys.argv[1]) if len(sys.argv) > 1 else 13)
    cases = []
    edge_vals = [0, 1, -1, 2, -2, 3, -3, 4, 7, -8, 15, -16, 16, 17]
    for a in [0, 1, -1, 3, -4]:
        for b in [0, 1, -1, 2, -5]:
            for c in edge_vals[:8]:
                cases.append(((a, b), (c, rnd.randint(-5, 5)), (b, a), (rnd.choice(edge_vals), 0)))
    # c with zero real part
    for _ in range(300):
        cases.append(((rnd.randint(-9, 9), rnd.randint(-9, 9)), (0, rnd.randint(-20, 20)),
                      (rnd.randint(-9, 9), rnd.randint(-9, 9)), (rnd.randint(-20, 20), rnd.randint(-20, 20))))
    # large coefficients
    for _ in range(400):
        B = 10**rnd.randint(1, 12)
        cases.append(((rnd.randint(-B, B), rnd.randint(-B, B)), (rnd.randint(-B, B), rnd.randint(-B, B)),
                      (rnd.randint(-B, B), rnd.randint(-B, B)), (rnd.randint(-B, B), rnd.randint(-B, B))))
    # g1 = g2 (same z), g2 = 0 (z2 = 1)
    for _ in range(200):
        g = (rnd.randint(-30, 30), rnd.randint(-30, 30))
        cases.append((g, (rnd.randint(-40, 40), rnd.randint(-40, 40)), rnd.choice([g, (0, 0)]),
                      (rnd.randint(-40, 40), rnd.randint(-40, 40))))
    # exhaustive small box over residues that matter (g mod 4, c mod 16 enough for mod 32)
    for _ in range(1500):
        cases.append(((rnd.randint(-4, 4), rnd.randint(-4, 4)), (rnd.randint(-16, 16), rnd.randint(-16, 16)),
                      (rnd.randint(-4, 4), rnd.randint(-4, 4)), (rnd.randint(-16, 16), rnd.randint(-16, 16))))
    nsafe = nunsafe = nex = 0; bad = []
    for i, (g1, c1, g2, c2) in enumerate(cases):
        ex = 200 if i % 3 == 0 or abs(g1[0]) < 50 else 0
        r = check(g1, c1, g2, c2, exact_n=ex)
        if r[0] == "ok" and r[1] and ex: nex += 1
        if r[0] != 'ok': bad.append(r)
        elif r[1]: nsafe += 1
        else: nunsafe += 1
    print("cases", len(cases), "safe", nsafe, "unsafe", nunsafe, "failures", len(bad), "safe with exact n<200 check", nex)
    for b in bad[:20]: print(b)

if __name__ == '__main__':
    main()
