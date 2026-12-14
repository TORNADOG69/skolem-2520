# Primitivity in the hard-preset abc reduction

2026-12-14. Follows #27 and uses the n=4 mod 48 necessary condition from the earlier hard-preset drafts. The new primitivity statement removes the gcd loss in #27; it does not make the available effective-abc cutoff usable.

For n>0 divisible by 4, let q=2−i, v=3+2i, D=(4−i)conj(q)^n+34 q^n and W=v^n D as in #27. Then gcd(Re W,Im W)=1. In fact, if a rational prime p outside {5,13} divides W as a Gaussian integer, v is a unit modulo p, and D=0 mod p forces equal norms of its two terms. Hence p divides (34²−17)*5^n=17*67*5^n. It suffices to exclude 5,13,17,67:

- Mod 5 evaluate i=2. The v factor is 2, and D reduces to 2*4^n, both nonzero.
- Mod 17 evaluate i=−4. The v factor is 12, and D reduces to 8*15^n, both nonzero.
- Mod 13 evaluate i=−5. The v factor is 6. A zero of D would require 7^n=2, whereas fourth powers in the nonzero group are {1,3,9}.
- Mod 67 the Gaussian ring is the field with 67² elements. The ratio q/conj(q) has norm 1, so its order divides 68. For 4|n its n-th power has 17th power 1. A zero of D would require that power to equal −(4−i)/34=−8+2i, whose 17th power is −i instead.

The last computation is an exact modular multiplication: starting from (1,0), repeat (a,b)→(−8a−2b,2a−8b) mod 67 seventeen times. It gives (0,66). The split evaluations are one-coordinate tests: a nonzero value in just one residue embedding already excludes divisibility by the rational prime.

For n=4 mod 16, the norm of D also has v_17 exactly 1. Write D=(4−i)[conj(q)^n+2(4+i)q^n]. At i=−4 the bracket is 15^n mod 17. At i=4 it is 6^n−15^n, nonzero because 6/15=−3 mod 17 has order 16. The bracket is therefore a unit at both primes above 17, and the prefactor has norm 17. This is consistent with the restriction excluding 17|n already noted in #12.

## Effect on the actual possible zero

At a zero, Re W=−n/2. The primitive integer triple in #27 is therefore already a=(n/2)^2, b=(Im W)^2, c=|W|². In particular c>29²*65^n, with no n² denominator, c is odd, and every prime dividing c is 1 mod 4 (a prime 3 mod 4 dividing a sum of two squares would divide both coordinates). Neither this polynomial improvement nor changing to the grouping by 5 improves the exponential comparison enough to bridge #12 to the published abc threshold; the naive radical growth bound in the 5-grouping is (13*sqrt(65))^n, already larger than 65^n before applying an abc exponent. What remains is a specialized effective estimate substantially stronger at the actual triples, or a different proof route. No zero-free conclusion follows.
