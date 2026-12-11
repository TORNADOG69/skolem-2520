"""Exact finite checks for the polynomial anchor-cover note (stdlib only)."""
from fractions import Fraction
from math import prod


def valuation(x, p):
    f = Fraction(x)
    assert f
    def count(n):
        k = 0
        while n % p == 0:
            n //= p
            k += 1
        return k
    return count(f.numerator) - count(f.denominator)


def q(n):
    x = n + 3
    return (x**3 - 19)*(x*x + x + 1)


def crt(pairs):
    m = prod(d for _, d in pairs)
    return sum(a*(m//d)*pow(m//d, -1, d) for a, d in pairs) % m


def lift(p, k):
    roots = [0]
    m = 1
    for _ in range(k):
        roots = [r + j*m for r in roots for j in range(p)
                 if q(r+j*m) % (p*m) == 0]
        assert roots
        m *= p
    return roots


def main():
    assert (valuation(7**3-19, 3), valuation(3*7**2, 3)) == (4, 1)
    for m in range(2, 501):
        assert any(q(n) % m == 0 for n in range(m))
    for n in range(2000):
        assert q(n) > 0
        a = 2*n-1
        assert valuation(a*(n*n+1), 3) == valuation(Fraction(a, 2), 3)
    primes = (2, 3, 5, 7, 19, 23)
    separation = {}
    for p in primes:
        if p == 2:
            separation[p] = 1
        else:
            assert q(Fraction(1, 2))
            separation[p] = max(0, valuation(q(Fraction(1, 2)), p))+1
    for k in range(max(separation.values())+1, 14):
        pairs = [(lift(p, k)[0], p**k) for p in primes]
        n = crt(pairs)
        assert n >= 0 and q(n) > 0
        for p in primes:
            assert valuation(q(n)*(2*n-1), p) >= k
            assert valuation(Fraction(2*n-1, 2), p) < separation[p]
    print("PASS: 499 moduli, 2000 value/anchor checks, deep mixed-prime lifts")


if __name__ == "__main__":
    main()
