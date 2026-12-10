# Prime factors of a zero index have forced exponents, and 5, 13 never divide it

2026-12-11. Same sequence and indexing as the [README](README.md): u(n) = 4 Re((-4+7i)^n) + 8 Re((8+i)^n) + n, index 0 at the initial 12. Write X = -4+7i, Y = 8+i and V(n) = Re X^n + 2 Re Y^n, so u(n) = 4V(n) + n. Nothing here bounds the size of a zero, so this is not a proof that the sequence never hits zero.

## 0. There is at most one zero

This is already implicit in the README. Any zero has n = 16k+4, and the base-17 lifting shows that for every j exactly one class of k modulo 17^j satisfies the zero condition modulo 17^j. Two different nonnegative integers cannot agree modulo every power of 17, so at most one k works. Writing kappa for the 17-adic integer whose digits verify.py computes, the sequence has a zero exactly when kappa is a nonnegative ordinary integer, that is, when its base-17 digits are eventually all 0. The 10^2520 certificate says that if this happens, it does not happen in the first 2100 digits.

## 1. The exact-valuation lemma

Let p be an odd prime not dividing 65, and n = p^a c with a >= 1 and p not dividing c. Write w for the Teichmueller lift in Z[i]/p^K. For any Gaussian unit z modulo p, z^(p^a) and w(z mod p)^(p^a) agree modulo p^(a+1). Raising w to the power p applies Frobenius. That is the identity for split p and complex conjugation for inert p, and conjugation does not change real parts. Hence

    V(n) = R_p(c) := Re w(X^c) + 2 Re w(Y^c)   (mod p^(a+1)).

At a zero, 4V(n) = -n has p-adic valuation exactly a. So **v_p(R_p(c)) = a exactly**. R_p(c) depends only on c modulo L_p, the lcm of the orders of X and Y modulo p. If R_p(c) is exactly 0 or a unit, that class is impossible. Otherwise it forces one exponent. Earlier notes used only V(n) = 0 mod p. Lifting one power further is what gives the extra strength. The 23 note is the special case where both real parts vanish exactly.

Exact zeros of R_p(c) are vanishing sums of four roots of unity with weights 1, 1, 2, 2. The script decides these exactly by reducing modulo the cyclotomic polynomial, not by numerics. Besides the "both real parts vanish" type, other small cancellations occur, for example 1 + 2 Re(zeta_3) = 0 at p = 179.

## 2. The primes 5 and 13

At p = 5 (or 13), under the embedding of Z[i] in Z_p where one Gaussian prime above p is the uniformizer, two of the four roots are divisible by p. Their n-th powers vanish modulo p^n. The other two are units. If p^a || n, then u(n) = 2 w(z1^c) + 4 w(z2^c) + p^a c modulo p^(a+1). The first two terms equal 2 w(z1^c)(1 + 2 zeta) with zeta in mu_(p-1). The product of (1 + 2 zeta) over mu_(p-1) is 1 - 2^(p-1), which is -15 or -4095, so each factor has valuation at most 1. This leaves only a = 1. A full-period sweep of n = 228 mod 1008 with p || n and u(n) = 0 mod p^2 finds no solution, for p = 5 and for p = 13.

## 3. Result

If u(n) = 0, then n = 12m with m coprime to 2, 3, 5, 7 and 13. Among primes 11 <= p < 3000, only these can divide m:

157, 163, 293, 379, 401, 773, 797, 809, 1229, 1277, 1303, 1433, 1453, 1627, 1733, 1787, 1801, 1831, 1877, 1901, 2221, 2243, 2371, 2551, 2741 to the first power exactly, and 331 to the second power exactly.

That is 26 of the 425 primes in the range. The other 399 cannot divide a zero index at any power. Together with the [500 sieve](Skolem-Largest-Prime-Factor-2026-12-09.md), the only primes from 5 to 500 left are 157 (exponent 1) and 331 (exponent 2), which answers the next test proposed in the [23 note](Skolem-Exclude-23-2026-12-10.md). The 157-squared exclusion there is recovered.

## 4. What this does not do

Roughly 6% of primes survive, with no sign of thinning out. Prime-factor sieves like this one can keep shrinking the set of possible zeros, but they cannot reach an empty set by themselves. The survey also notes that u has zeros modulo every m. The missing ingredient is an upper bound on a zero. All four complex roots have absolute value sqrt(65). For even n, with (2+i)^n = x + iy and (3+2i)^n = s + it,

    u(n) = 12 x s + 4 y t + n,

and the leading part 65^(n/2) (12 cos(phi) cos(psi) + 4 sin(phi) sin(psi)) vanishes along the whole curve tan(phi) tan(psi) = -3 in the 2-torus, with phi = n arg(2+i) and psi = n arg(3+2i). Baker-type bounds handle the case where the dominant part vanishes only at isolated points. This curve is exactly why the sequence is outside the known decidable classes. A zero would need the orbit to come within about n 65^(-n/2) of that curve. Heuristically that has negligible chance beyond the 10^2520 bound, but that is a heuristic, not a proof.

## Reproduce

    python3 valuation_sieve.py              # primes below 700, about 3 s, asserts PASS
    python3 valuation_sieve.py --max 3000   # the full table above, a few minutes

Standard library only. The 700 run asserts the survivor list {157:1, 163:1, 293:1, 331:2, 379:1, 401:1}. The lemma was also checked against direct exponentiation on random n, and against independent full-period brute-force sweeps for p = 5, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 59, 67, 71, 103, 107. The identity in section 4 was checked for n < 60.

AI assistance was used in deriving and checking this note. No independent review or claim of novelty is implied. The v1.0 certificate and Zenodo deposit are unchanged.
