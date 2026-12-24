#!/usr/bin/env python3
"""Independent checker for the smallest full case of PR #24's construction (PR #20 Theorem 1, N = 377, p = 5):
for all integers A1, A2, B with A1 + A2 odd,
    u(n) = n + 2Re((A1 + B i) z1^n) + 2Re((A2 - B i) z2^n),   z1 = -19+4i, z2 = -16+11i,
is nonzero for every n >= 0.  Written from scratch: shares no code with the other checkers.  Run: python3 -I <file>"""
import random, sys
Z1, Z2 = (-19, 4), (-16, 11)
def mul(a, b, m=None):
    r = (a[0]*b[0] - a[1]*b[1], a[0]*b[1] + a[1]*b[0])
    return (r[0] % m, r[1] % m) if m else r
def power(a, n, m=None):
    r, b = (1, 0), a
    while n:
        if n & 1: r = mul(r, b, m)
        b = mul(b, b, m); n >>= 1
    return r
def conj(a): return (a[0], -a[1])
def u(n, A1, A2, B, m=None):
    w1 = mul((A1, B), power(Z1, n, m), m); w2 = mul((A2, -B), power(Z2, n, m), m)
    v = n + 2*w1[0] + 2*w2[0]
    return v % m if m else v
ok = True
def check(name, c):
    global ok; print(("ok   " if c else "FAIL ") + name); ok &= bool(c)

# Step 0: setting. N(z1) = N(z2) = 377 = 13*29, odd and prime to 5.
check("0. N(z1) = N(z2) = 377 = 13*29, prime to 2 and 5", Z1[0]**2+Z1[1]**2 == 377 == Z2[0]**2+Z2[1]**2 and 13*29 == 377)

# Step 1 (2-adic, finite): u(n) mod 4 depends only on n mod 4 and A1, A2, B mod 4 (z^4 = 1 mod 4).
check("1a. z^4 == 1 mod 4 for z = z1, z1bar, z2, z2bar", all(power(z, 4, 4) == (1, 0) for z in (Z1, conj(Z1), Z2, conj(Z2))))
two_ok = True
for A1 in range(4):
    for A2 in range(4):
        if (A1 + A2) % 2 == 0: continue
        for B in range(4):
            for n in range(4, 8):        # n mod 4, representatives >= 4 (u mod 4 is 4-periodic from n = 0 on)
                if u(n, A1, A2, B, 4) == 0 and n % 4 != 2: two_ok = False
check("1b. if A1 + A2 is odd, every n with 4 | u(n) has n == 2 mod 4 (exhaustive over n, A1, A2, B mod 4)", two_ok)

# Step 2 (5-adic signs, finite): embed i -> I with I^2 = -1 in Z_5 (I == 2 mod 5).  For n == 2 mod 4 the
# Teichmueller part of x^n is omega(x)^2 = Legendre symbol (x/5) = +-1 exactly.
def leg5(x): x %= 5; return 0 if x == 0 else (1 if x in (1, 4) else -1)
I0 = 2
eps = [leg5(z[0] + z[1]*I0) for z in (Z1, conj(Z1), Z2, conj(Z2))]
check("2a. Legendre signs (z1, z1bar, z2, z2bar | 5) under i -> 2: %s = (e, -e, e, -e)" % eps, eps[0] == -eps[1] == eps[2] == -eps[3] != 0)
# S = sum_k eps_k * phi(c_k), c = (A1 + B i, A1 - B i, A2 - B i, A2 + B i); as a formal Z-linear form in (A1, A2, B, B*I):
coef = {'A1': eps[0] + eps[1], 'A2': eps[2] + eps[3], 'BI': eps[0] - eps[1] - eps[2] + eps[3]}
check("2b. S = %s * A1 + %s * A2 + %s * B*I vanishes identically (exact, in Z[I])" % (coef['A1'], coef['A2'], coef['BI']), all(v == 0 for v in coef.values()))

# Step 3 (valuation lemma, proved by the binomial theorem): for y in Z_5 and integer n >= 1,
#   v_5((1+5y)^n - 1) >= v_5(n) + 1, since v_5(C(n,j) 5^j) >= v_5(n) - v_5(j) + j >= v_5(n) + 1 for j >= 1.
from math import comb
def v5(x):
    if x == 0: return 99
    c = 0
    while x % 5 == 0: x //= 5; c += 1
    return c
lem = all(v5(comb(n, j) * 5**j) >= v5(n) + 1 for n in range(1, 400) for j in range(1, n + 1))
check("3. binomial bound v_5(C(n,j) 5^j) >= v_5(n) + 1 for 1 <= j <= n < 400 (the lemma's only input)", lem)
# Consequence: for n == 2 mod 4, u(n) = n + S + (terms of valuation >= v_5(n)+1) = n + (higher), so v_5(u(n)) = v_5(n).
random.seed(377); val_ok = True; M = 5**14
for _ in range(3000):
    A1 = random.randint(-50, 50); A2 = random.randint(-50, 50)
    if (A1 + A2) % 2 == 0: A2 += 1
    B = random.randint(-50, 50); s = random.randint(0, 6)
    n = 4*random.randint(0, 10**9) + 2
    # force v_5(n) = s with n == 2 mod 4: n = 5^s * k, k odd-ish chosen so 5^s k == 2 mod 4 and 5 ∤ k
    k = random.randint(1, 10**8)
    while (5**s * k) % 4 != 2 or k % 5 == 0: k += 1
    n = 5**s * k
    if v5(u(n, A1, A2, B, M)) != s: val_ok = False
check("3b. v_5(u(n)) = v_5(n) on 3000 random members and n == 2 mod 4 with v_5(n) = 0..6 (computed mod 5^14)", val_ok)

# Step 4: n = 0 and direct search.
check("4a. u(0) = 2(A1 + A2) is odd*2, never 0", all(u(0, a1, a2, b) == 2*(a1 + a2) for a1, a2, b in [(1, 0, 5), (-3, 8, -2), (7, -6, 1)]))
random.seed(1); direct = True
for _ in range(60):
    A1 = random.randint(-9, 9); A2 = random.randint(-9, 9)
    if (A1 + A2) % 2 == 0: A2 += 1
    B = random.randint(-9, 9)
    if any(u(n, A1, A2, B) == 0 for n in range(0, 400)): direct = False
check("4b. exact search: no zero n < 400 for 60 random members", direct)
# Negative control: with A1 + A2 even the 2-adic step fails, and the anchor alone doesn't exclude every class.
check("5. negative control: with A1 + A2 even, 4 | u(n) happens for some n == 0 mod 4", any(u(n, 1, 1, 0, 4) == 0 and n % 4 == 0 for n in range(4, 8)) or any(u(n, 2, 0, 1, 4) == 0 and n % 4 == 0 for n in range(4, 8)))
print("ALL CHECKS PASSED" if ok else "SOME CHECK FAILED"); sys.exit(0 if ok else 1)
