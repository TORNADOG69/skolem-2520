#!/usr/bin/env python3
"""Checks for Skolem-Bound-and-Frobenius-2026-12-11.md (Eq. 13 sequence).

u(n) = 4 Re((-4+7i)^n) + 8 Re((8+i)^n) + n.

  bound P      Newton-lift the unique 17-adic root kappa to precision 17^P and
               report the zero-free range it certifies (uses gmpy2 if present).
  frobenius    check the Frobenius congruence and the non-vanishing of T up to s<=15000.
  density      the numerical survival experiment (heuristic only; slow).
"""
import sys, time, hashlib, random
if hasattr(sys, 'set_int_max_str_digits'): sys.set_int_max_str_digits(0)
try:
    from gmpy2 import mpz, invert
except ImportError:                     # stdlib fallback, slower
    mpz = int
    def invert(a, m): return pow(int(a), -1, int(m))

def gmul(x, y, m):
    a, b = x; c, d = y
    return ((a*c - b*d) % m, (a*d + b*c) % m)

def gpow(z, e, m):
    r = (mpz(1), mpz(0)); z = (z[0] % m, z[1] % m); e = int(e)
    while e:
        if e & 1: r = gmul(r, z, m)
        z = gmul(z, z, m); e >>= 1
    return r

X0, Y0 = (mpz(-4), mpz(7)), (mpz(8), mpz(1))

def F(k, m):
    # zeros of u are n = 16k+4; F(k) = u(16k+4)/4 = 4k+1 + Re A^(4k+1) + 2 Re B^(4k+1), A=X^4, B=Y^4
    a = gpow(X0, 16*k + 4, m); b = gpow(Y0, 16*k + 4, m)
    return (4*k + 1 + a[0] + 2*b[0]) % m

def bound(P):
    m17 = mpz(17)
    # A^4 = B^4 = 1 mod 17, so F(k + 17^j t) = F(k) + 4*17^j t mod 17^(j+1):
    # every residue of k mod 17^j that is a root lifts to exactly one root mod 17^(j+1).
    A, B = gpow(X0, 4, m17), gpow(Y0, 4, m17)
    assert gpow(A, 4, m17) == (1, 0) and gpow(B, 4, m17) == (1, 0)
    roots = [d for d in range(17) if F(mpz(d), m17) == 0]
    assert len(roots) == 1
    k, j = mpz(roots[0]), 1
    while j < P:                         # Newton: precision j -> min(2j, P)
        J = min(2*j, P)
        mJ, mj, mm = m17**J, m17**j, m17**(2*j + 1)
        fk = F(k, mm)
        d = ((F(k + mj, mm) - fk) % mm) // mj % mj   # F'(k) mod 17^j (a unit, = 4 mod 17)
        assert d % 17 == 4
        k = (k - (fk % mJ) * invert(d, mJ)) % mJ
        j = J
    M = m17**P
    assert F(k, M) == 0                  # fresh, independent substitution
    n = 16*k + 4                         # least n >= 0 with u(n) = 0 mod 4*17^P (in this class)
    D = len(str(n)) - 1                  # 10^D <= n
    return k, n, (D if n > 10**D else D - 1)

def frobenius():
    import math
    def gm(a, b): return (a[0]*b[0] - a[1]*b[1], a[0]*b[1] + a[1]*b[0])
    def gp(z, e):
        r = (1, 0)
        while e:
            if e & 1: r = gm(r, z)
            z = gm(z, z); e >>= 1
        return r
    X, Y, Xc, Yc = (-4, 7), (8, 1), (-4, -7), (8, -1)
    u = lambda n: 4*gp(X, n)[0] + 8*gp(Y, n)[0] + n
    def T(P, q, r):
        if P % 4 == 1: return 4*gp(X, q + r)[0] + 8*gp(Y, q + r)[0] + r
        return 4*gm(gp(Xc, q), gp(X, r))[0] + 8*gm(gp(Yc, q), gp(Y, r))[0] + r
    small = [p for p in range(3, 300) if all(p % d for d in range(2, int(p**.5) + 1))]
    rnd = random.Random(2026)
    for _ in range(5000):
        P = rnd.choice(small); q = rnd.randint(1, 8); r = rnd.randint(0, 80)
        assert (u(q*P + r) - T(P, q, r)) % P == 0
    # T never vanishes for s = q+r <= 15000 (reduces to statements about V, see the note)
    S0 = 15000; V = []; x = (1, 0); y = (1, 0)
    for d in range(S0 + 1):
        V.append(x[0] + 2*y[0]); x = gm(x, X); y = gm(y, Y)
    assert all(V[d] != 0 for d in range(S0 + 1))
    assert not any(1 <= 4*V[s] + s <= s for s in range(1, S0 + 1))
    assert not any(4*65*V[d] == -(1 + d) for d in range(S0))
    assert not any(4*65**2*V[d] == -(2 + d) for d in range(S0))
    for s in range(1, 60):               # direct check of the reduction on small s
        for q in range(1, s + 1):
            for P in (5, 7):
                assert T(P, q, s - q) != 0
    print('frobenius PASS')

def is_prime(n):
    if n < 2: return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % p == 0: return n == p
    d, s = n - 1, 0
    while d % 2 == 0: d //= 2; s += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        x = pow(a, d, n)
        if x in (1, n - 1): continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1: break
        else: return False
    return True

def S(n):
    s = 0
    while 12*65**((s + 1)/2) + (s + 1) < (n - (s + 1))/(s + 1): s += 1
    return s

def survives(n):
    for s in range(1, S(n) + 1):
        for q in range(1, s + 1):
            r = s - q
            if (n - r) % q == 0 and ((n - r)//q) % 2 and is_prime((n - r)//q): return False
    return True

def density():
    rnd = random.Random(1)
    for D, N in ((20, 400), (40, 400), (80, 400), (160, 150)):
        c = 0
        for _ in range(N):
            n = rnd.randrange(10**D, 10**(D + 1)); n = n - n % 1008 + 228
            c += survives(n)
        print('D', D, 'S', S(10**D), 'survive %d/%d' % (c, N), flush=True)

if __name__ == '__main__':
    cmd = sys.argv[1] if len(sys.argv) > 1 else 'frobenius'
    if cmd == 'bound':
        P = int(sys.argv[2]); t = time.time(); k, n, D = bound(P)
        print('P', P, 'smallest surviving n has', len(str(n)), 'digits; no zero for 0 <= n <= 10^%d' % D,
              '(%.0fs)' % (time.time() - t))
        print('sha256 n', hashlib.sha256(str(n).encode()).hexdigest())
    elif cmd == 'frobenius': frobenius()
    elif cmd == 'density': density()
    else: sys.exit(__doc__)
