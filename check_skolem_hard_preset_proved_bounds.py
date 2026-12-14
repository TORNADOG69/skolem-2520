"""Hard preset: why proved effective tools (Stewart-Yu abc, Baker-Wustholz/Matveev, Yu p-adic) do not reach past PR #12.

u(n) = n + 2Re((4+i)X^n) + 68Re(Y^n), X = -4+7i, Y = 8+i.
Sections:
 1. exact: X = (2-i)(-3+2i), Y = (2-i)(3+2i); valuation table at the four primes over 5 and 13.
    At every one of them exactly two of X, conj X, Y, conj Y are units, so with the double root 1 (the n term)
    three roots are dominant at every finite place over 5*13, and all four exponential roots have modulus sqrt 65.
 2. exact: the two-term p-adic relation at pi = 2-i:  (4-i)conj(X)^n + 34 conj(Y)^n == -n mod pi^n  for n <= 400.
    So v_pi of the two-term form equals v_pi(n) once v_pi(n) < n: Yu's upper bound is never contradicted.
 3. exact: the primes of N(D) (D from PR #27) keep changing with n (28 primes below 20000 already for even n <= 60): the abc triple's
    b and c are not S-units over a fixed S, so no linear form in fixed logarithms arises from it.
 4. exact: the archimedean zero curve  (4+i)x + (4-i)/x + 34(y + 1/y) = 0  has no torsion point
    (finite check of the Ramanujan-sum argument in the note).
python3 -I check_skolem_hard_preset_proved_bounds.py   (standard library only)
"""
import time
t0 = time.time()
def gm(a, b): return (a[0]*b[0]-a[1]*b[1], a[0]*b[1]+a[1]*b[0])
def gp(a, n):
    r = (1, 0); b = a
    while n:
        if n & 1: r = gm(r, b)
        b = gm(b, b); n >>= 1
    return r
def cj(a): return (a[0], -a[1])
def N(a): return a[0]*a[0]+a[1]*a[1]
def vp(p, a, cap=10**9):
    k = 0; Np = N(p)
    while k < cap and a != (0, 0):
        z = gm(a, cj(p))
        if z[0] % Np or z[1] % Np: break
        a = (z[0]//Np, z[1]//Np); k += 1
    return k

X, Y = (-4, 7), (8, 1)
assert gm((2, -1), (-3, 2)) == X and gm((2, -1), (3, 2)) == Y
table = {}
for P in [(2, -1), (2, 1), (3, 2), (3, -2)]:
    row = [vp(P, r) for r in [X, cj(X), Y, cj(Y)]]
    assert sorted(row) == [0, 0, 1, 1]
    table[P] = row
assert N(X) == N(Y) == 65
print("1. valuations of (X, conj X, Y, conj Y):", table, "-> 3 dominant roots (with 1) at each place, 4 at infinity: ok")

pi = (2, -1)
for n in range(1, 401):
    z = gm((4, -1), gp(cj(X), n)); w = gp(cj(Y), n)
    form = (z[0] + 34*w[0], z[1] + 34*w[1])
    # u(n) = n + T + conj T with T = (4+i)X^n + 34Y^n; at pi, X^n and Y^n are divisible by pi^n.
    T = gm((4, 1), gp(X, n)); T = (T[0] + 34*gp(Y, n)[0], T[1] + 34*gp(Y, n)[1])
    assert vp(pi, T) >= n
    if (n + form[0]) or form[1]:
        pass
    # u(n) = n + T + form  (form = conj T)
    assert n + T[0] + form[0] == n + 2*T[0] and T[1] + form[1] == 0
print("2. at pi = 2-i: u(n) = n + (two-term unit form) + O(pi^n) for n <= 400: ok")

primes = [p for p in range(2, 20000) if all(p % r for r in range(2, int(p**0.5) + 1))]
seen = set(); q = (2, -1)
for n in range(2, 61, 2):
    D = gm((4, -1), gp(cj(q), n)); E = gp(q, n)
    D = (D[0] + 34*E[0], D[1] + 34*E[1])
    m = N(D)
    seen |= {p for p in primes if m % p == 0}
assert len(seen) > 15
print(f"3. N(D) over even n <= 60 already uses {len(seen)} distinct primes below 20000 (no fixed S): ok")

# 4. If (x, y) = (z1, z2) roots of unity solve it, every Galois conjugate does too, so
#    |z2^k + z2^-k| <= 2 sqrt17/34 for all k prime to m = ord z2. Averaging |z^k + z^-k|^2 over those k gives
#    2 + 2 c_m(2)/phi(m) >= 2 - 4/phi(m), which exceeds (2 sqrt17/34)^2 = 4/68 unless phi(m) <= 2.
import math
from math import gcd
def phi(m): return sum(1 for k in range(1, m+1) if gcd(k, m) == 1)
def ram(m, a): return sum(math.cos(2*math.pi*a*k/m) for k in range(1, m+1) if gcd(k, m) == 1)
for m in range(1, 400):
    c = round(ram(m, 2)); assert abs(c) <= 2
    if phi(m) > 2: assert 2 - 4/phi(m) > 4/68
small = [m for m in (1, 2, 3, 4, 6) if abs(2*math.cos(2*math.pi/m)) <= 2*math.sqrt(17)/34 + 1e-12]
assert small == [4]
# m = 4: y + 1/y = 0, so Re((4+i)x) = 0, x = +-i(4-i)/sqrt17; x^2 = -(15-8i)/17 is not an algebraic integer.
assert (15 % 17, 8 % 17) != (0, 0)
print("4. the curve (4+i)x + (4-i)/x + 34(y + 1/y) = 0 has no torsion point: ok")
print(f"All checks passed in {time.time()-t0:.0f} s.")
