"""Exact checks for Skolem-New-Hard-Anchor-Obstruction-2026-12-12.md.

Preset: u(n) = n + 2 Re((4+i) X^n) + 68 Re(Y^n), X = -4+7i, Y = 8+i.
Sisters: S_ab(n) = n + 2 Re(i^a (4+i) X^n) + 68 Re(i^b Y^n), a,b in 0..3.
Standard library only. Run: python3 -I check_skolem_new_hard_anchor_obstruction.py
"""
import sys
from hashlib import sha256
from math import lcm, isqrt
from itertools import product
from fractions import Fraction
sys.set_int_max_str_digits(0)

U = [(1, 0), (0, 1), (-1, 0), (0, -1)]          # 1, i, -1, -i
X, Y = (-4, 7), (8, 1)
ALPHA = [X, (-4, -7), Y, (8, -1)]
COEF = [(4, 1), (4, -1), (34, 0), (34, 0)]

def mul(a, b, m=None):
    r = (a[0]*b[0] - a[1]*b[1], a[0]*b[1] + a[1]*b[0])
    return r if m is None else (r[0] % m, r[1] % m)

def pw(a, n, m=None):
    r = (1, 0)
    while n:
        if n & 1:
            r = mul(r, a, m)
        a = mul(a, a, m)
        n >>= 1
    return r

def twisted(n, eps, m):
    """n + sum_j c_j eps_j alpha_j^n mod m (eps indexes U), Gaussian residue."""
    s0, s1 = n % m, 0
    for j in range(4):
        t = mul(mul(COEF[j], U[eps[j]], m), pw(ALPHA[j], n, m), m)
        s0 += t[0]; s1 += t[1]
    return s0 % m, s1 % m

def sister(a, b, n, m):
    c = mul(U[a], (4, 1), m); d = mul(U[b], (68, 0), m)
    return (n + 2*mul(c, pw(X, n, m), m)[0] + mul(d, pw(Y, n, m), m)[0]) % m

# 0. The preset itself.
BIG = 10**30
assert [sister(0, 0, n, BIG) for n in range(6)] == [76, 499, 4134, 37393, 228720, 1799543]
print("0. preset terms 76, 499, 4134, 37393, 228720, 1799543: ok")

# 1. Archimedean constant. Diagonal 2346; cross bound 2*(17 + 1156/2 + 4*34*sqrt17).
#    Need 2346 - 1190 - 272*sqrt17 > 34, i.e. 1122 > 272*sqrt17.
assert 1122**2 > 272**2 * 17
assert all(n*n < 34 * 65**n for n in range(1, 200))
print("1. averaging margin: 2346 - 2*(17+578+136*sqrt17) > 34 > n^2/65^n for n>=1: ok")

# 2. Relative trace over Q(i): |avg| <= 1/2 for roots of unity outside mu4 (orders up to 240).
import cmath
for e in range(1, 241):
    M = lcm(4, e)
    ks = [k for k in range(1, M) if k % 4 == 1 and all(k % q for q in range(2, M) if M % q == 0 and all(q % r for r in range(2, q)))]
    z = cmath.exp(2j*cmath.pi/e)
    t = sum(z**k for k in ks)/len(ks)
    if e in (1, 2, 4):
        assert abs(abs(t) - 1) < 1e-9
    else:
        assert abs(t) <= 0.5 + 1e-9, (e, t)
print("2. |t(xi)| <= 1/2 off mu4 for orders <= 240 (the proof covers all orders): ok")

# 3. Y/conj(Y) is not a root of unity; so 34(Y^n + eps conj(Y)^n) != 0 for n != 0.
assert all(mul(Y, u) != (8, -1) for u in U)
print("3. Y and conj(Y) are not associates: ok")

# 4. mu4 twists: over a full period modulo 1104, only the 16 conjugate-symmetric patterns
#    (eps2 = conj eps1, eps4 = conj eps3) ever vanish. All alpha_j are units mod 1104.
M = 1104
def order(z, m):
    k, w = 1, z
    while w != (1, 0):
        w = mul(w, z, m); k += 1
    return k
P = lcm(M, order(X, M), order((-4, -7), M), order(Y, M), order((8, -1), M))
conj = {0: 0, 1: 3, 2: 2, 3: 1}
alive = set()
for eps in product(range(4), repeat=4):
    cs = [mul(COEF[j], U[eps[j]], M) for j in range(4)]
    p = [(1, 0)]*4
    for n in range(P):
        s0, s1 = n, 0
        for j in range(4):
            t = mul(cs[j], p[j], M); s0 += t[0]; s1 += t[1]
        if s0 % M == 0 and s1 % M == 0:
            alive.add(eps); break
        p = [mul(p[j], ALPHA[j], M) for j in range(4)]
sym = {e for e in product(range(4), repeat=4) if e[1] == conj[e[0]] and e[3] == conj[e[2]]}
assert alive == sym and len(sym) == 16
print(f"4. mod 1104 over its full period {P}: the surviving mu4 twists are exactly the 16 sisters: ok")

# 5. n = -1: none of the 256 mu4 twists vanishes. 65*value = -65 + sum c_j eps_j conj(alpha_j).
for eps in product(range(4), repeat=4):
    s = (-65, 0)
    for j in range(4):
        t = mul(mul(COEF[j], U[eps[j]]), (ALPHA[j][0], -ALPHA[j][1]))
        s = (s[0] + t[0], s[1] + t[1])
    assert s != (0, 0)
# n <= -2: (2*sqrt17 + 68)/65 < 2.
assert (2*isqrt(17*10**12) + 68*10**6) < 2*65*10**6
print("5. n = -1 never a twisted zero; n <= -2 excluded by size: ok")

# 6. Sisters: each has one branch mod 48, a unique 17-adic lift, and no zero below 10^1260.
P0 = 48
for z in (X, Y):
    assert pw(z, P0, 48) == (1, 0) and pw(z, P0, 17) == (1, 0)
least = []
digest = sha256()
for a, b in product(range(4), repeat=2):
    rs = [r for r in range(P0) if sister(a, b, r, 48) == 0]
    assert len(rs) == 1
    r = rs[0]
    ks = [k for k in range(17) if sister(a, b, r + P0*k, 48*17) == 0]
    assert len(ks) == 1
    k, q = ks[0], 17
    for _ in range(10):                     # q: 17 -> 17^1024
        Q = q*q; m = 48*Q
        A = sister(a, b, r + P0*k, m)
        B = (sister(a, b, r + P0*(k+q), m) - A) % m
        assert A % (48*q) == 0 and B % (48*q) == 0 and (B // (48*q)) % 17 == 1
        k += q * ((-(A // (48*q)) * pow(B // (48*q), -1, q)) % q)
        q = Q
        assert sister(a, b, r + P0*k, 48*q) == 0
    n0 = r + P0*k
    least.append(n0)
    digest.update(f"{a},{b},{n0};".encode())
    print(f"   sister (a,b)=({a},{b}): branch n = {r} mod 48, least candidate has {len(str(n0))} digits")
assert min(least) > 10**1260
print("6. every sister has at most one nonnegative zero and none below 10^1260: ok")
print("   candidates SHA-256:", digest.hexdigest())

# 7. Contrast with Eq (13): its sister n + 4Re(iX^n) + 8Re(iY^n) vanishes at n = 0
#    (the 23-adic anchor of the proof on main).
v = 0 + 4*mul((0, 1), pw(X, 0))[0] + 8*mul((0, 1), pw(Y, 0))[0]
assert v == 0
print("7. Eq (13) anchor: twist i gives an exact zero at n = 0, the anchor behind the main proof: ok")
print("All checks passed.")
