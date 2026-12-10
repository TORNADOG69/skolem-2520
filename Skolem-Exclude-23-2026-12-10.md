# No Skolem zero index is divisible by 23

2026-12-10. For u(n) = 4 Re((-4+7i)^n) + 8 Re((8+i)^n) + n, with index 0 at the initial 12, we prove that u(n) = 0 implies 23 does not divide n. The earlier [prime-factor sieve](Skolem-Largest-Prime-Factor-2026-12-09.md) still allowed 23. This excludes every multiple of 23, with no bound on n or on its other prime factors. It does not show that the sequence has no zero.

## 1. A necessary residue modulo 528

Use n = 228 mod 1008 from the [previous local restrictions](Skolem-Prime-Factor-Restriction-2026-12-08.md). Assume 23 divides n. Write X=-4+7i and Y=8+i. Each has norm 65 and is a unit modulo both 11 and 23. Since both primes are 3 mod 4, the Gaussian rings modulo them are fields of orders 121 and 529; the powers therefore have periods dividing 120 and 528. Together with the linear term in u, n = 228 mod 1008, and 23 | n, the joint period of the tests is lcm(1008,11,120,23,528) = 1275120. In that period only 55 indices meet the two index congruences. Checking u(n) mod 253 leaves five residues, all 276 mod 528. Direct exponentiation gives X^276 = Y^276 = 2i mod 23. Thus both Re(X^n) and Re(Y^n) vanish modulo 23 separately, not just in their linear combination.

## 2. A contradiction for every 23-adic valuation of n

Write n = 23^a c with a >= 1 and 23 not dividing c. For either z=X or z=Y, reduction modulo 23 gives Re((z^c)^(23^a)) = Re(z^c): Frobenius conjugates Gaussian integers in this field each time it is applied. Hence z^c and -conjugate(z^c) are congruent modulo 23. If Gaussian integers A and B are congruent modulo 23^j, j>=1, expansion of (B+(A-B))^23 shows A^23 = B^23 modulo 23^(j+1). Apply this a times. Since 23^a is odd, z^n + conjugate(z^n) is divisible by 23^(a+1). Division by 2 is valid at 23. Therefore both real-part terms in u(n) are divisible by 23^(a+1), but n is not. In particular u(n) cannot equal zero. This argument does not assume that any finite-modulus surviving residue is an actual zero.

Combining this with the earlier 500-sieve leaves 157 and 331 as the only possible prime factors between 5 and 500. At least one prime factor must still be above 500. The next useful test is whether the same individual trace cancellation occurs on any of the branches that survive for 157 or 331. The v1.0 finite-bound result and Zenodo deposit are unchanged.

## Exact reproduction

The following Python 3 script performs the 55-case check with Gaussian powers. As a separate cross-check we swept the same period using the two integer trace recurrences T(n+2)=s*T(n+1)-65*T(n), initialized by T(0)=2 and T(1)=s, with s=-8 and 16. It also returned five residues, all 276 mod 528.

~~~python
from math import lcm

def mul(z, w, m):
    a, b = z
    c, d = w
    return (a*c-b*d) % m, (a*d+b*c) % m

def pw(z, n, m):
    r = (1, 0)
    while n:
        if n % 2:
            r = mul(r, z, m)
        z = mul(z, z, m)
        n //= 2
    return r

X, Y = (-4, 7), (8, 1)
J = lcm(1008, 11, 120, 23, 528)
start = 23 * ((228 * pow(23, -1, 1008)) % 1008)
indices = range(start, J, 1008 * 23)
assert len(indices) == 55
survive = [n for n in indices
           if (4*pw(X,n,253)[0] + 8*pw(Y,n,253)[0] + n) % 253 == 0]
assert len(survive) == 5 and {n % 528 for n in survive} == {276}
for z in (X, Y):
    assert pw(z, 120, 11) == (1, 0)
    assert pw(z, 528, 23) == (1, 0)
    assert pw(z, 276, 23) == (0, 2)
print('PASS: 23 cannot divide a zero index')
~~~

AI assistance was used in developing and cross-checking this note. No independent peer review or claim of novelty in the literature is implied.
