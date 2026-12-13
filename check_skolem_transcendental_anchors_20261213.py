#!/usr/bin/env python3
"""Exact input checks; does not test p-adic Schanuel."""
def mul(x, y):
    a, b = x
    c, d = y
    return (a*c-b*d, a*d+b*c)


def power(x, n):
    y = (1, 0)
    while n:
        if n % 2:
            y = mul(y, x)
        x = mul(x, x)
        n //= 2
    return y


def val(x, prime):
    a, b = x
    c, d = prime
    norm = c*c + d*d
    v = 0
    while True:
        q, r = a*c + b*d, b*c - a*d
        if q % norm or r % norm:
            return v
        a, b = q // norm, r // norm
        v += 1


def eval_i(x, i, modulus):
    return (x[0]+x[1]*i) % modulus


def lift_i(p, i, digits):
    m = p
    for _ in range(digits-1):
        i += m * (-(i*i+1)//m * pow(2*i, -1, p) % p)
        m *= p
        assert (i*i+1) % m == 0
    return i, m


xc = (-4, -7)
for p, i, z, primes in [
    (5, 2, (8, -1), ((3, 2), (3, -2))),
    (13, 8, (8, 1), ((2, 1), (2, -1))),
]:
    assert tuple(val(xc, a) for a in primes) == (1, 0)
    assert tuple(val(z, a) for a in primes) == (0, 1)
    i, m = lift_i(p, i, 16)
    a, b = (eval_i(w, i, m) for w in (xc, z))
    A, B = pow(a, 48, m), pow(b, 48, m)
    assert A % p == B % p == 1
    assert len({(1, 0), power(xc, 48), power(z, 48)}) == 3
    for x in range(150):
        n = 4 + 48*x
        actual = n + eval_i(mul((4, -1), power(xc, n)), i, m)
        actual += 34*eval_i(power(z, n), i, m)
        affine = n + (4-i)*pow(a, 4, m)*pow(A, x, m)
        affine += 34*pow(b, 4, m)*pow(B, x, m)
        assert (actual-affine) % m == 0
print("Passed 300 exact affine-branch comparisons and Gaussian valuation checks.")
