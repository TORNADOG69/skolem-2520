#!/usr/bin/env python3
"""Proof check: u(n) = 4 Re((-4+7i)^n) + 8 Re((8+i)^n) + n is never 0 (n >= 0).

Step 1 (mod M = 1,275,120 = 2^4 3^2 5 7 11 23): via the integer recurrence, u mod M is
        periodic from n = 1 with period M, and its only zero class is n = 753204 mod M.
        So any zero has 23 | n and n = 36 mod 48.
Step 2 (23-adic): for n = 36 mod 48 with 23^a || n, a >= 1, Re X^n and Re Y^n are both
        0 mod 23^(a+1), so v_23(u(n)) = a and u(n) != 0.
Stdlib only. Add --exact to also evaluate u(753204) exactly (682,748 digits).
"""
import sys, random
if hasattr(sys, 'set_int_max_str_digits'): sys.set_int_max_str_digits(0)
X, Y = (-4, 7), (8, 1)

def gm(a, b, m=None):
    r = (a[0]*b[0] - a[1]*b[1], a[0]*b[1] + a[1]*b[0])
    return r if m is None else (r[0] % m, r[1] % m)

def gp(z, e, m=None):
    r = (1, 0)
    while e:
        if e & 1: r = gm(r, z, m)
        e >>= 1
        if e: z = gm(z, z, m)
    return r

def u(n, m=None):
    v = 4*gp(X, n, m)[0] + 8*gp(Y, n, m)[0] + n
    return v if m is None else v % m

def step1():
    # characteristic polynomial (x^2+8x+65)(x^2-16x+65)(x-1)^2
    #   = x^6 - 10x^5 + 19x^4 - 532x^3 + 5267x^2 - 8970x + 4225
    c = [10, -19, 532, -5267, 8970, -4225]
    seq = [u(n) for n in range(40)]
    assert seq[:4] == [12, 49, 374, 6003]
    assert all(seq[n] == sum(c[i]*seq[n-1-i] for i in range(6)) for n in range(6, 40))
    M = 1275120
    assert M == 2**4 * 3**2 * 5 * 7 * 11 * 23
    a = [s % M for s in seq[:6]]
    for n in range(6, M + 8):
        a.append(sum(c[i]*a[n-1-i] for i in range(6)) % M)
    assert a[1:7] == a[1+M:7+M]           # state repeats, so period M from n = 1 on
    zeros = [n for n in range(1, 1 + M) if a[n] == 0]
    assert zeros == [753204] and u(0) == 12
    assert 753204 % 23 == 0 and 753204 % 48 == 36
    # the smaller modulus 1104 = 48*23 is already enough
    M2, P2 = 1104, 255024
    b = [x % M2 for x in seq[:6]]
    for n in range(6, P2 + 8):
        b.append(sum(c[i]*b[n-1-i] for i in range(6)) % M2)
    assert b[1:7] == b[1+P2:7+P2]
    z2 = [n for n in range(1, 1 + P2) if b[n] == 0]
    assert z2 and all(n % 23 == 0 and n % 48 == 36 for n in z2)
    print('step 1 (small modulus): every zero of u mod 1104 has 23 | n and n = 36 mod 48')
    print('step 1: u(n) = 0 mod', M, 'only for n = 753204 mod', M, '(so 23 | n, n = 36 mod 48)')

def step2():
    p = 23
    inv = pow(65, -1, p)
    for z in (X, Y):
        w = gm(z, z, p); w = (w[0]*inv % p, w[1]*inv % p)   # z^2/65 mod 23, norm 1
        assert gp(w, 24, p) == (1, 0)                       # norm-one group of F_529 has order 24
        assert gp(w, 18, p) == (0, 1)                       # (z^2/65)^18 = i mod 23
    print('step 2: (X^2/65)^18 = (Y^2/65)^18 = i mod 23, order divides 24')
    # numerical illustration of the consequence v_23(u(n)) = v_23(n) on the class
    K = 12; m = p**K
    def v(x, cap):
        if x == 0: return cap
        k = 0
        while x % p == 0: x //= p; k += 1
        return k
    rnd = random.Random(7)
    for _ in range(2000):
        n = 753204 + 1275120*rnd.randrange(10**6)
        if v(n, 99) < K - 1:
            assert v(u(n, m), K) == v(n, 99) and v(gp(X, n, m)[0], K) > v(n, 99) and v(gp(Y, n, m)[0], K) > v(n, 99)
    for a_ in range(1, 9):                # force high 23-adic valuation
        q = p**(a_ - 1)
        t = (-32748 * pow(1275120 // 23, -1, q)) % q if q > 1 else 0   # makes 23^a | n
        n = 753204 + 1275120*t
        if (n // p**a_) % p == 0: n += 1275120*q                    # then v_23(n) = a exactly
        assert n % p**a_ == 0 and (n // p**a_) % p
        assert v(u(n, m), K) == a_
    print('checked: v_23(u(n)) = v_23(n) on 2000 random n and for v_23(n) = 1..8')

if __name__ == '__main__':
    step1(); step2()
    if '--exact' in sys.argv:
        n = 753204; U = u(n)
        k = 0
        while U % 23 == 0: U //= 23; k += 1
        print('exact: u(753204) has v_23 =', k)
        assert k == 1
    print('PASS: u(n) != 0 for every n >= 0')
