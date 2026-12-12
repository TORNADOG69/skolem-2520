"""Certificate checks for the hard preset's conductor-independent twist obstruction."""
from math import gcd

ROOTS = [(-4, 7), (-4, -7), (8, 1), (8, -1)]
COEFFS = [(4, 1), (4, -1), (34, 0), (34, 0)]

def split_residues(x, p):
    a, b = x
    return [(a + b * i) % p for i in range(p) if (i*i + 1) % p == 0]

for a, b in ROOTS:
    assert a*a + b*b == 65
for p in (5, 13):
    for x in ROOTS:
        residues = split_residues(x, p)
        assert len(residues) == 2 and residues.count(0) == 1

# Every admissible denominator divides gcd(4*5^r, 12*13^s) = 4
# for all r,s >= 0, since neither wild prime divides the other tame part.
assert gcd(4,12)==4 and 12 % 5 and 4 % 13
for r in range(32):
    for s in range(32):
        assert gcd(4*5**r,12*13**s) == 4

def red17(z):
    return (z[0] + 4*z[1]) % 17

assert (4*4+1)%17 == 0
assert all(red17(x) for x in ROOTS)
assert [red17(c) for c in COEFFS] == [8,0,0,0]
assert 17 < 5*5 and 2*5+68 < 2*65
print("Passed: eight Gaussian split checks, 1,024 ramification examples, mod-17 constants and negative-index bound.")
