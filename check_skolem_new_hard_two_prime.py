"""Exact checks for Skolem-New-Hard-Two-Prime-Criterion-2026-12-12.md.

Preset: u(n) = n + 2 Re((4+i) X^n) + 68 Re(Y^n), X = -4+7i, Y = 8+i.
Standard library only. Run: python3 -I check_skolem_new_hard_two_prime.py
"""
import sys
from hashlib import sha256
from math import isqrt
sys.set_int_max_str_digits(0)

def gm(a, b): return (a[0]*b[0] - a[1]*b[1], a[0]*b[1] + a[1]*b[0])
def gp(a, n):
    r = (1, 0)
    while n:
        if n & 1: r = gm(r, a)
        a = gm(a, a); n >>= 1
    return r
def u(n): return n + 2*gm((4, 1), gp((-4, 7), n))[0] + 68*gp((8, 1), n)[0]
def v(x, p):
    if x == 0: return 10**9
    c = 0
    while x % p == 0: x //= p; c += 1
    return c

# 0. Terms and factorizations X = -(2-i)(3-2i), Y = (2-i)(3+2i).
assert [u(n) for n in range(6)] == [76, 499, 4134, 37393, 228720, 1799543]
assert gm((-1, 0), gm((2, -1), (3, -2))) == (-4, 7) and gm((2, -1), (3, 2)) == (8, 1)
print("0. terms and factorizations: ok")

# 1. Size: |u(n)| < 77*65^(n/2) <= 65^(ceil(n/2)+2) / 54 for n >= 1 (exact, squared).
for n in range(1, 400):
    assert u(n)**2 < 77**2 * 65**n
    m = (n + 1)//2 + 2
    assert 77**2 * 65**n < 65**(2*m)
print("1. |u(n)| < 65^(ceil(n/2)+2) for 1 <= n < 400 (the proof covers all n): ok")

def root(p, k):
    r, m = {5: 2, 13: 8}[p], p
    for _ in range(k):
        m *= p; r = (r - (r*r + 1)*pow(2*r, -1, m)) % m
    return r % p**k

def H(p, n, k):
    """p=5: embedding with 2-i -> 0, H5(n) = n + (4-i)conj(X)^n + 34 conj(Y)^n.
       p=13: embedding with 3-2i -> 0, H13(n) = n + (4-i)conj(X)^n + 34 Y^n."""
    m = p**k; i = root(p, k)
    last = (8 - i) if p == 5 else (8 + i)
    return (n + (4 - i)*pow((-4 - 7*i) % m, n, m) + 34*pow(last % m, n, m)) % m

# 2. The embeddings kill exactly the claimed factors.
i5, i13 = root(5, 8), root(13, 8)
assert (2 - i5) % 5 == 0 and (-4 + 7*i5) % 5 == 0 and (8 + i5) % 5 == 0
assert (-4 - 7*i5) % 5 and (8 - i5) % 5
assert (3 - 2*i13) % 13 == 0 and (-4 + 7*i13) % 13 == 0 and (8 - i13) % 13 == 0
assert (-4 - 7*i13) % 13 and (8 + i13) % 13
print("2. 2-i divides X, Y at 5; 3-2i divides X, conj(Y) at 13; the other two are units: ok")

# 3. u(n) = H_p(n) mod p^n (exact, small n).
for n in range(1, 120):
    for p in (5, 13):
        k = n
        assert (u(n) - H(p, n, k)) % p**k == 0
print("3. u(n) = H5(n) mod 5^n and u(n) = H13(n) mod 13^n for n < 120: ok")

# 4. Unique zeros zeta5 (branch n = 0 mod 4) and zeta13 (branch n = 4 mod 12), lifted digit by digit.
def zeta(p, K):
    per, res = {5: (4, 0), 13: (12, 4)}[p]
    t = [x for x in range(p) if H(p, res + per*x, 1) == 0]
    assert len(t) == 1
    z, q = res + per*t[0], p
    for k in range(2, K + 1):
        hits = [z + per*q*d for d in range(p) if H(p, z + per*q*d, k) == 0]
        assert len(hits) == 1
        z = hits[0]; q *= p
    return z % p**K
K = 200
z5, z13 = zeta(5, K), zeta(13, K)
print("4. zeta5 mod 5^200 SHA-256:", sha256(str(z5).encode()).hexdigest()[:32])
print("   zeta13 mod 13^200 SHA-256:", sha256(str(z13).encode()).hexdigest()[:32])

# 5. v5(u(n)) = v5(n - zeta5) and v13(u(n)) = v13(n - zeta13) on the zero branch n = 4 mod 48.
for n in range(4 + 48*(K//48 + 1), 20000, 48):
    U = u(n)
    assert v(U, 5) == min(v(n - z5, 5), K) or v(n - z5, 5) >= K
    assert v(U, 13) == min(v(n - z13, 13), K) or v(n - z13, 13) >= K
print("5. valuations of u(n) match distances to zeta5 and zeta13 for n = 4 mod 48, 196 < n < 20000: ok")

# 6. No integer twisted zero of either three-term function (any roots of unity).
#    n >= 0: |sum| >= (34 - sqrt17) 65^(n/2) > n.  n = -1: (34 - sqrt17)/sqrt65 > 1.
#    n <= -2: |sum| <= (34 + sqrt17)/65 < 2.
s17 = isqrt(17*10**20)/10**10
assert all((34 - s17 - 1e-9)*65**(n/2) > n for n in range(0, 200))
assert (34 - s17 - 1e-9) > 65**0.5
assert (34 + s17 + 1e-9) < 2*65
print("6. no integer anchor at 5 or 13 for any twist: ok")
print("All checks passed.")
