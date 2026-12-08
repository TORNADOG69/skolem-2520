#!/usr/bin/env python3
"""Exact base-17 lifting for Eq. (13) of the Skolem and Positivity survey."""
import argparse
import hashlib

def mul(x, y, modulus):
    a, b = x
    c, d = y
    return ((a*c-b*d) % modulus, (a*d+b*c) % modulus)

def power(x, e, modulus):
    y = (1, 0)
    while e:
        if e & 1:
            y = mul(x, y, modulus)
        e //= 2
        x = mul(x, x, modulus)
    return y

def check(condition, message):
    if not condition:
        raise ArithmeticError(message)

def certify(digits, precision):
    target = 10**digits
    # n=4*m, m=1 (mod 4), therefore n=16*k+4 for k>=0.
    modulus = 17**precision
    check(16*modulus + 4 > target, "precision too low for the requested bound")
    A = power((-4, 7), 4, modulus)
    B = power((8, 1), 4, modulus)
    check(A == (-2047 % modulus, 3696 % modulus) and B == (3713 % modulus, 2016 % modulus), "wrong fourth powers")
    x, y = A, B
    a, b = power(A, 4, modulus), power(B, 4, modulus)
    check(tuple(c % 17 for c in a) == (1, 0) and tuple(c % 17 for c in b) == (1, 0), "wrong step modulo 17")
    k, d = 0, 1
    for _ in range(precision):
        # F(k)=4*k+1+Re(A^(4*k+1))+2*Re(B^(4*k+1)).
        base = 4*k+1+x[0]+2*y[0]
        check(base % d == 0, "current prefix is not a root")
        j = (-(base//d)*13) % 17  # 13 = inverse of 4 mod 17
        k += d*j
        x = mul(x, power(a, j, modulus), modulus)
        y = mul(y, power(b, j, modulus), modulus)
        a, b = power(a, 17, modulus), power(b, 17, modulus)
        d *= 17
    m = 4*k+1
    check((m+power(A,m,modulus)[0]+2*power(B,m,modulus)[0])%modulus == 0, "final direct substitution failed")
    candidate = 16*k+4
    check(candidate > target, "a modular candidate is inside this bound; no conclusion")
    return k, candidate

def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--digits", type=int, default=2520)
    p.add_argument("--precision", type=int, default=2100)
    p.add_argument("--certificate", action="store_true", help="print the exact k residue and smallest surviving n")
    a = p.parse_args()
    if not (1 <= a.digits <= 3200 and 1 <= a.precision <= 3200):
        p.error("use digits and precision between 1 and 3200")
    g, h = (1, 0), (1, 0)
    first = []
    for n in range(4):
        first.append(4*g[0]+8*h[0]+n)
        g = (-4*g[0]-7*g[1], 7*g[0]-4*g[1])
        h = (8*h[0]-h[1], h[0]+8*h[1])
    check(first == [12,49,374,6003], "sequence mismatch")
    k, candidate = certify(a.digits, a.precision)
    print(f"PASS: no zero for 0 <= n <= 10^{a.digits}")
    print(f"Modulus for k: 17^{a.precision}")
    print(f"Smallest surviving n has {len(str(candidate))} digits.")
    print("SHA256 of the decimal n (no newline):", hashlib.sha256(str(candidate).encode("ascii")).hexdigest())
    if a.certificate:
        print("k =",k)
        print("n =",candidate)

if __name__ == "__main__":
    main()
