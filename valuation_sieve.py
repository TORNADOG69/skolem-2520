#!/usr/bin/env python3
"""Exact-valuation sieve for prime factors of a zero index of
u(n) = 4 Re((-4+7i)^n) + 8 Re((8+i)^n) + n  (Eq. (13), Sec. 8.3 of the survey).

Lemma. Let p be an odd prime with p !| 65, write V(n) = Re X^n + 2 Re Y^n with
X = -4+7i, Y = 8+i, and let n = p^a c with a >= 1 and p !| c. Then
    V(n) = R_p(c) := Re w(X^c) + 2 Re w(Y^c)   (mod p^(a+1)),
where w is the Teichmueller lift in Z[i]/p^K. Since u(n) = 4V(n) + n and
v_p(n) = a, a zero forces v_p(R_p(c)) = a exactly. R_p(c) depends only on
c mod L_p, L_p = lcm of the orders of X and Y mod p.

Standard library only. Usage: python3 valuation_sieve.py [--max P]
"""
import argparse
from math import gcd

def mul(x, y, m):
    a, b = x; c, d = y
    return ((a*c - b*d) % m, (a*d + b*c) % m)

def pw(z, e, m):
    r = (1, 0)
    while e:
        if e & 1: r = mul(r, z, m)
        z = mul(z, z, m); e >>= 1
    return r

X, Y = (-4, 7), (8, 1)

def factor(n):
    f, d = {}, 2
    while d*d <= n:
        while n % d == 0: f[d] = f.get(d, 0) + 1; n //= d
        d += 1
    if n > 1: f[n] = f.get(n, 0) + 1
    return f

def primes(lo, hi):
    s = bytearray([1])*hi
    s[0:2] = b'\0\0'
    for i in range(2, int(hi**0.5)+1):
        if s[i]: s[i*i::i] = bytearray(len(s[i*i::i]))
    return [p for p in range(lo, hi) if s[p]]

def lcm(a, b): return a*b//gcd(a, b)

def order(z, p, N, fN):
    o = N
    for q, e in fN.items():
        for _ in range(e):
            if o % q == 0 and pw(z, o//q, p) == (1, 0): o //= q
    return o

# --- exact test that a sum of roots of unity vanishes -----------------------
def polymod(a, b):                       # integer polys, b monic, lists low->high
    a = a[:]
    while len(a) >= len(b):
        c = a[-1]
        if c:
            s = len(a) - len(b)
            for i, bi in enumerate(b): a[s+i] -= c*bi
        a.pop()
    return a

def polydiv_exact(a, b):                 # a/b, b monic, exact
    a = a[:]; q = [0]*(len(a)-len(b)+1)
    for s in range(len(q)-1, -1, -1):
        c = a[s+len(b)-1]; q[s] = c
        for i, bi in enumerate(b): a[s+i] -= c*bi
    assert not any(a)
    return q

_cyc = {}
def cyclotomic(d):
    if d not in _cyc:
        num = [-1] + [0]*(d-1) + [1]
        for e in range(1, d):
            if d % e == 0: num = polydiv_exact(num, cyclotomic(e))
        _cyc[d] = num
    return _cyc[d]

def vanishes(roots, coefs, field):
    """roots: residues in a cyclic group (F_p or Z[i]/p), all of order | D.
    Decide exactly whether sum coef*w(root) = 0, w = Teichmueller lift."""
    p, inert = field
    N = p*p-1 if inert else p-1
    fN = factor(N)
    if inert:
        g = next((a, b) for a in range(p) for b in range(1, p)
                 if all(pw((a, b), N//q, p) != (1, 0) for q in fN))
        P = lambda z, e: pw(z, e, p)
        one = (1, 0)
    else:
        g = next(a for a in range(2, p) if all(pow(a, N//q, p) != 1 for q in fN))
        P = lambda z, e: pow(z, e, p)
        one = 1
    D = 1
    for r in roots: D = lcm(D, order_any(r, P, one, N, fN))
    h = P(g, N//D)                       # generator of the order-D subgroup
    logs, e, cur = {}, 0, one
    while e < D:
        logs[cur] = e; cur = (mul(cur, h, p) if inert else cur*h % p); e += 1
    poly = [0]*D
    for r, c in zip(roots, coefs): poly[logs[r]] += c
    return not any(polymod(poly, cyclotomic(D)))

def order_any(z, P, one, N, fN):
    o = N
    for q, e in fN.items():
        for _ in range(e):
            if o % q == 0 and P(z, o//q) == one: o //= q
    return o

def possible_valuations(p, K=10):
    """Return {a: count} of exact valuations a>=1 compatible with
    n = 228 (mod 1008); raise if some class is unresolved."""
    inert = p % 4 == 3
    N = p*p-1; fN = factor(N)
    L = lcm(order(X, p, N, fN), order(Y, p, N, fN)); g = gcd(L, 1008)
    m = p**K
    tX, tY = pw(X, p**(2*K), m), pw(Y, p**(2*K), m)          # Teichmueller lifts
    if not inert: r = next(r for r in range(2, p) if (r*r+1) % p == 0)
    out = {}
    for c0 in {(228*pow(p, -w, 1008)) % g for w in range(1, K)}:
        for c in range(c0, L, g):
            x, y = pw(X, c, p), pw(Y, c, p)
            if (x[0] + 2*y[0]) % p: continue
            R = (pw(tX, c, m)[0] + 2*pw(tY, c, m)[0]) % m
            v = next((v for v in range(K) if R % p**(v+1)), K)
            if v == K:
                if inert:
                    roots = [x, (x[0], -x[1] % p), y, (y[0], -y[1] % p)]
                else:
                    roots = [(z[0] + s*z[1]) % p for z in (x, y) for s in (r, p-r)]
                if not vanishes(roots, [1, 1, 2, 2], (p, inert)):
                    raise ArithmeticError(f"unresolved class p={p} c={c}")
                continue                  # R_p(c) = 0 exactly: no valuation fits
            if c % g == (228*pow(p, -v, 1008)) % g:
                out[v] = out.get(v, 0) + 1
    return out

def ramified_check(p):
    """p in (5,13): the unit roots give R(c) = 2 z1 (1 + 2 z) with z a root of
    unity in Z_p, and prod over mu_(p-1) of (1+2z) = 1 - 2^(p-1) has v_p = 1,
    so only a = 1 is possible.  Rule out a = 1 by a full-period sweep."""
    assert (1 - 2**(p-1)) % p == 0 and (1 - 2**(p-1)) % (p*p) != 0
    a, m = 1, p*p
    P = (p*p-1)*p**a                      # eventual period of powers mod p^(a+1)
    T = lcm(lcm(1008, m), P); step = lcm(1008, p)
    start = next(n for n in range(228, 228+step, 1008) if n % p == 0)
    A, B = pw(X, start, m), pw(Y, start, m); SA, SB = pw(X, step, m), pw(Y, step, m)
    for n in range(start, start+T, step):
        if n % m and (4*(A[0] + 2*B[0]) + n) % m == 0: return False
        A, B = mul(A, SA, m), mul(B, SB, m)
    return True

def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--max', type=int, default=700)
    args = ap.parse_args()
    # sanity: the lemma on random instances
    import random
    rnd = random.Random(1)
    for p in (11, 17, 23, 157, 331):
        for _ in range(10):
            a, c = rnd.randint(1, 3), rnd.randint(1, 10**5)
            if c % p == 0: continue
            K = a+2; m = p**K
            tX, tY = pw(X, p**(2*K), m), pw(Y, p**(2*K), m)
            lhs = (pw(X, p**a*c, p**(a+1))[0] + 2*pw(Y, p**a*c, p**(a+1))[0]) % p**(a+1)
            rhs = (pw(tX, c, m)[0] + 2*pw(tY, c, m)[0]) % p**(a+1)
            assert lhs == rhs
    assert ramified_check(5) and ramified_check(13)
    surv = {}
    for p in primes(11, args.max):
        if p == 13: continue
        out = possible_valuations(p)
        if out: surv[p] = sorted(out)
    print('5 and 13 cannot divide a zero index')
    print(f'primes 11 <= p < {args.max} that can divide a zero index, with forced exponent:')
    for p, a in surv.items(): print(f'  {p}: exponent {a}')
    if args.max == 700:
        assert surv == {157: [1], 163: [1], 293: [1], 331: [2], 379: [1], 401: [1]}
        print('PASS')

if __name__ == '__main__':
    main()
