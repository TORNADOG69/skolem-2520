#!/usr/bin/env python3
"""Write-up section 13, part 3: zeros at n = -1 and the limits of congruence certificates.

u(n) = P(n) + 2Re(c1 z1^n) + 2Re(c2 z2^n), P(n) = n^2 + n, checked from the integer
recurrence (char. poly (x-1)^3 (x^2 - 2Re z1 x + N1)(x^2 - 2Re z2 x + N2)), not from Z[i].

Example A (no certificate at all, but zero-free for n >= 0):
  z1 = 2+i, z2 = 3(2+i) = 6+3i, c1 = i z1, c2 = -i z2, so
  u(n) = n^2 + n - 2(1 - 3^(n+1)) Im((2+i)^(n+1)).
  (a) u(n) != 0 for n >= 0 (size: |u(n)| >= 2(3^(n+1) - 1) - n^2 - n > 0); exact check n < 400.
  (b) u has a zero mod every m <= 3000 (the continuous extension of u to the profinite
      integers vanishes at -1; checked by brute force on the eventually periodic sequence mod m).
Example B (two-sided zero at n = -1, yet certified):
  z1 = -19+4i, z2 = -16+11i (N = 377), c_j = i z_j, u(n) = n^2 + n - 2Im(z1^(n+1)) - 2Im(z2^(n+1)).
  (a) the two-sided value u(-1) = 0, so every m prime to 377 has zeros (checked m <= 500);
  (b) moduli 841, 169, 49, 29, 32, 25, 13, 9, 109, 37, 349, 113, 53 form a certificate for n >= 0
      (preperiods handled; n below the largest preperiod checked exactly); no zero n < 400.
Pure Python 3, about 1-3 minutes.
"""
import math, sys
def isprime(x): return x > 1 and all(x % d for d in range(2, int(x**.5)+1))
def polymul(a, b):
    r = [0]*(len(a)+len(b)-1)
    for i, x in enumerate(a):
        for j, y in enumerate(b): r[i+j] += x*y
    return r
def cpow(z, n):
    r = (1, 0)
    for _ in range(n): r = (r[0]*z[0]-r[1]*z[1], r[0]*z[1]+r[1]*z[0])
    return r
def exact(z1, z2, c1, c2, n):
    a, b = cpow(z1, n), cpow(z2, n)
    return n*n + n + 2*(c1[0]*a[0]-c1[1]*a[1]) + 2*(c2[0]*b[0]-c2[1]*b[1])
def setup(z1, z2, c1, c2):
    cp = polymul(polymul(polymul([-1, 1], [-1, 1]), [-1, 1]), [z1[0]**2+z1[1]**2, -2*z1[0], 1])
    cp = polymul(cp, [z2[0]**2+z2[1]**2, -2*z2[0], 1]); k = 7; coef = [-cp[i] for i in range(k)]
    init = [exact(z1, z2, c1, c2, n) for n in range(k + 30)]
    for n in range(k, k + 30): assert init[n] == sum(coef[i]*init[n-k+i] for i in range(k))
    return k, coef, init
def orbit(k, coef, init, m):
    """preperiod mu, period lam, and the values u(0..mu+lam-1) mod m"""
    st = [x % m for x in init[:k]]; seen = {}; vals = []; n = 0
    while tuple(st) not in seen:
        seen[tuple(st)] = n; vals.append(st[0]); st = st[1:] + [sum(coef[i]*st[i] for i in range(k)) % m]; n += 1
        assert n < 3*10**6
    mu = seen[tuple(st)]; return mu, n - mu, vals
def has_zero_mod(k, coef, init, m, cap=5*10**7):
    """scan u(n) mod m until a zero appears or the state repeats (then there is no zero)"""
    st = [x % m for x in init[:k]]; seen = set(); n = 0
    while True:
        if st[0] == 0: return True
        t = tuple(st)
        if t in seen: return False
        seen.add(t); st = st[1:] + [sum(coef[i]*st[i] for i in range(k)) % m]; n += 1
        if n > cap: raise RuntimeError(f'no zero and no repeat after {cap} steps mod {m}')
fails = 0

# Example A
z1, z2 = (2, 1), (6, 3); c1 = (-z1[1], z1[0]); c2 = (z2[1], -z2[0])          # i z1, -i z2
kA = setup(z1, z2, c1, c2)
for n in range(400):
    v = exact(z1, z2, c1, c2, n); im = cpow(z1, n+1)[1]
    assert v == n*n + n - 2*(1 - 3**(n+1))*im
    if v == 0 or im == 0: fails += 1; print('A: zero or Im = 0 at', n)
nozero = [m for m in range(2, 3001) if not has_zero_mod(*kA, m)]
print('A(a) no zero for n < 400 (and Im((2+i)^m) != 0, so |u| >= 2(3^(n+1)-1) - n^2 - n > 0 for all n >= 0)')
print('A(b) moduli m <= 3000 without a zero mod m:', nozero[:10], '(expect none)'); fails += bool(nozero)

# Example B
z1, z2 = (-19, 4), (-16, 11); c1 = (-z1[1], z1[0]); c2 = (-z2[1], z2[0])        # i z_j
kB = setup(z1, z2, c1, c2)
bad = [m for m in range(2, 501) if math.gcd(m, 377) == 1 and not has_zero_mod(*kB, m)]
print('B(a) moduli m <= 500 prime to 377 without a zero mod m:', bad, '(expect none, since u(-1) = 0 two-sided)'); fails += bool(bad)
mods = [841, 169, 49, 29, 32, 25, 13, 9, 109, 37, 349, 113, 53]
conds = []; MU = 0
for m in mods:
    mu, lam, vals = orbit(*kB, m); MU = max(MU, mu)
    Zs = {n % lam for n in range(mu, mu + lam) if vals[n] == 0}     # residues of n mod lam, valid for n >= mu
    if isprime(m) and m > 7 and lam % m == 0 and math.gcd(lam // m, m) == 1 and math.gcd(m, 377) == 1:
        T = lam // m; proj = {z % T for z in Zs}; conds.append((T, proj))   # n mod m is a free CRT coordinate
    else:
        conds.append((lam, Zs))
L, S = 1, {0}
for T, Zs in sorted(conds, key=lambda c: len(c[1])/c[0]):
    L2 = math.lcm(L, T); S = {s + j*L for s in S for j in range(L2//L) if (s + j*L) % T in Zs}; L = L2
small = [n for n in range(max(MU, 400)) if exact(z1, z2, c1, c2, n) == 0]
print(f'B(b) certificate: survivors {len(S)} after CRT (L = {L}), largest preperiod {MU}, exact zeros n < 400: {small}')
fails += bool(S) + bool(small)
print('ALL PASS' if fails == 0 else f'{fails} FAILURES'); sys.exit(1 if fails else 0)
