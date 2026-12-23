#!/usr/bin/env python3
"""Independent verifier for Claim B certificates.
u(n) = n^2 + n + 2Re(z1^n) + 2Re(z2^n).
For each modulus m: find preperiod mu and period lam of the state (z1^k, z2^k) mod m
by explicit cycle detection. For n >= mu, u(n) mod m depends only on (n mod m, (n-mu) mod lam),
so it is periodic with period P = lcm(m, lam). Zero set S_m = {r mod P : m | u(n) for n = r (mod P), n >= mu}.
Combine all S_m by CRT over n mod lcm(P_m). Empty intersection + no common-zero n < max(mu) => certificate valid.
"""
import json, sys, random
from math import gcd

def lcm(a, b): return a*b//gcd(a, b)

def gmul_mod(a, b, m):
    return ((a[0]*b[0]-a[1]*b[1]) % m, (a[0]*b[1]+a[1]*b[0]) % m)

def gpow_mod(z, n, m):
    r = (1 % m, 0); b = (z[0] % m, z[1] % m)
    while n:
        if n & 1: r = gmul_mod(r, b, m)
        b = gmul_mod(b, b, m); n >>= 1
    return r

def u_mod(n, z1, z2, m):
    a = gpow_mod(z1, n, m); b = gpow_mod(z2, n, m)
    return (n*n + n + 2*a[0] + 2*b[0]) % m

def cycle(z1, z2, m):
    seen = {}; s1 = (1 % m, 0); s2 = (1 % m, 0); k = 0; reals = []
    while (s1, s2) not in seen:
        seen[(s1, s2)] = k; reals.append((2*s1[0] + 2*s2[0]) % m)
        s1 = gmul_mod(s1, z1, m); s2 = gmul_mod(s2, z2, m); k += 1
    mu = seen[(s1, s2)]; lam = k - mu
    return mu, lam, reals

def is_prime(p):
    if p < 2: return False
    i = 2
    while i*i <= p:
        if p % i == 0: return False
        i += 1
    return True

def sqrt_mod(a, p):
    # Tonelli-Shanks, p odd prime; returns list of roots
    a %= p
    if a == 0: return [0]
    if pow(a, (p-1)//2, p) != 1: return []
    q, s = p-1, 0
    while q % 2 == 0: q //= 2; s += 1
    zz = 2
    while pow(zz, (p-1)//2, p) != p-1: zz += 1
    M, c, t, R = s, pow(zz, q, p), pow(a, q, p), pow(a, (q+1)//2, p)
    while t != 1:
        i, tt = 0, t
        while tt != 1: tt = tt*tt % p; i += 1
        b = pow(c, 1 << (M-i-1), p)
        M, c, t, R = i, b*b % p, t*b*b % p, R*b % p
    return sorted({R, p-R})

def crt(r1, m1, r2, m2):
    g = gcd(m1, m2)
    if (r2 - r1) % g: return None
    l = m1//g*m2
    k = ((r2 - r1)//g * pow(m1//g, -1, m2//g)) % (m2//g)
    return (r1 + m1*k) % l

def zero_set(z1, z2, m, direct_limit=400000):
    mu, lam, reals = cycle(z1, z2, m)
    P = lcm(m, lam)
    S = set()
    if is_prime(m) and m > 2 and gcd(m, lam) == 1 and P > direct_limit:
        # fast path: n <-> (n mod m, (n-mu) mod lam) bijective by CRT since gcd(m,lam)=1
        # condition: a^2 + a + c_k = 0 mod m with a = n mod m, c_k = reals[mu + j], j=(n-mu) mod lam
        # a^2+a+c = 0 <=> (2a+1)^2 = 1-4c
        inv2 = pow(2, -1, m)
        for j in range(lam):
            c = reals[mu + j]
            for rt in sqrt_mod(1 - 4*c, m):
                a = ((rt - 1)*inv2) % m
                # n = a mod m, n = mu + j mod lam
                S.add(crt(a, m, (mu + j) % lam, lam))
        how = 'fast'
    else:
        for n in range(mu, mu + P):
            j = (n - mu) % lam
            if (n*n + n + reals[mu + j]) % m == 0:
                S.add(n % P)
        how = 'direct'
    return mu, lam, P, S, how

def prime_factors(n):
    f = {}; d = 2
    while d*d <= n:
        while n % d == 0: f[d] = f.get(d, 0)+1; n //= d
        d += 1
    if n > 1: f[n] = f.get(n, 0)+1
    return f

def project_out(M, R, q):
    # exact elimination of the independent CRT coordinate n mod q^v
    while M % q == 0: M //= q
    return M, {r % M for r in R}

def combine(constraints, cap=4*10**7):
    """Exact satisfiability of: exists n with n mod P_i in S_i for all i.
    Greedy join with elimination of primes that no remaining constraint uses
    (n mod q^e is an independent CRT coordinate, so projecting it out is exact)."""
    cons = [(P, set(S)) for P, S in constraints]
    if any(not S for P, S in cons): return 'empty', 0
    # pre-eliminate private primes of each constraint
    changed = True
    while changed:
        changed = False
        for i, (P, S) in enumerate(cons):
            for q in prime_factors(P):
                if all(Pj % q for j, (Pj, _) in enumerate(cons) if j != i):
                    P, S = project_out(P, S, q); changed = True
            cons[i] = (P, S)
    M, A = 1, {0}
    rem = cons[:]
    while rem:
        best = min(range(len(rem)), key=lambda j: len(A)*len(rem[j][1])/gcd(M, rem[j][0]))
        P, S = rem.pop(best)
        g = gcd(M, P); byg = {}
        for b in S: byg.setdefault(b % g, []).append(b)
        newA = set()
        for a in A:
            for b in byg.get(a % g, ()):
                newA.add(crt(a, M, b, P))
            if len(newA) > cap: raise RuntimeError('blowup')
        M = lcm(M, P); A = newA
        if not A: return 'empty', M
        for q in list(prime_factors(M)):
            if all(Pj % q for Pj, _ in rem):
                M, A = project_out(M, A, q)
    return 'nonempty', (M, len(A))

def exact_u(n_max, z1, z2):
    out = []; w1 = (1, 0); w2 = (1, 0)
    for n in range(n_max):
        out.append(n*n + n + 2*w1[0] + 2*w2[0])
        w1 = (w1[0]*z1[0]-w1[1]*z1[1], w1[0]*z1[1]+w1[1]*z1[0])
        w2 = (w2[0]*z2[0]-w2[1]*z2[1], w2[0]*z2[1]+w2[1]*z2[0])
    return out

def verify_row(row):
    N, z1, z2, mods = row
    z1 = tuple(z1); z2 = tuple(z2)
    info = {}
    if mods is None:
        us = exact_u(80, z1, z2)
        zs = [n for n, v in enumerate(us) if v == 0]
        return ('null_ok' if zs else 'NULL_NO_ZERO', zs)
    cons = []; M0 = 0; flags = []
    for m in mods:
        mu, lam, P, S, how = zero_set(z1, z2, m)
        cons.append((P, S)); M0 = max(M0, mu)
        if gcd(m, N) > 1: flags.append(('gcd', m, gcd(m, N), mu))
    # n < M0 checked directly
    pre_bad = [n for n in range(M0) if all(u_mod(n, z1, z2, m) == 0 for m in mods)]
    status, L = combine(cons)
    if pre_bad or status != 'empty':
        return ('CERT_FAIL', pre_bad, status, L, flags)
    return ('cert_ok', L, flags)

def main():
    path = sys.argv[1]; mode = sys.argv[2] if len(sys.argv) > 2 else 'all'
    rows = [json.loads(l) for l in open(path)]
    idx = list(range(len(rows)))
    if mode.startswith('part'):
        k, K = map(int, mode[4:].split('/'))
        idx = [i for i in idx if i % K == k]
    res = {}
    for i in idx:
        try:
            r = verify_row(rows[i])
        except Exception as e:
            r = ('ERROR', repr(e))
        res.setdefault(r[0], []).append(i)
        if r[0] not in ('cert_ok', 'null_ok') or (len(r) > 2 and r[0] == 'cert_ok' and r[2]):
            print(i, rows[i], r, flush=True)
    print('SUMMARY', {k: len(v) for k, v in res.items()}, flush=True)

if __name__ == '__main__':
    main()
