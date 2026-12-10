# Eq. (13): any zero index has a prime factor above 1,921,062

Date: 2026-12-11. This combines two results already on branches of this repo:

- `check_skolem_200000_smooth.py` (branch research/skolem-200000-prime-factor, commit 8a2a54a):
  for each prime p it decides which exponents p^a can divide a zero index, and shows a
  200,000-smooth zero index is impossible.
- `bound_checks.py bound 20000` (branch finite-bound-frobenius-2026-12-11): the 17-adic
  lift shows there is no zero with 0 <= n <= 10^24607.

**Theorem (proved, by exact computation).** If u(n) = 0, then n has a prime factor
greater than 1,921,062.

*Argument.* Run the per-prime sieve of `check_skolem_200000_smooth.py` for every prime
p < 1,921,063. Exactly 4,242 primes (besides 2 and 3) can divide a zero index, each to
exponent 1 except 331, which must appear squared. A zero has n = 12m with m coprime to 6
(from n = 228 mod 1008). So if every prime factor of a zero index were at most 1,921,062,
the index would be at most 12 · prod(p^e) over those 4,242 primes, which has 24,605 digits
and is below 10^24607. That contradicts the 17-adic bound.

The first loop of `prime_branches` (testing Re X^s + 2 Re Y^s = 0 mod p over the short
period) is redone in C (`smooth_stage1.c`) for speed. Every candidate it finds then goes
through the original Python filters, exact-cancellation test and valuation lifting,
loaded unchanged from `check_skolem_200000_smooth.py`. As a cross-check, the script
asserts that the primes below 200,000 give exactly the published 555 primes and the
2,656-digit product. An earlier separate run of the C sieve with a 128-bit multiply
matched the 64-bit one line for line up to 1,950,000.

**Reading it honestly.** This is a stronger partial result, not a proof. The cutoff
grows with the 17-adic range, but only like the log of it: pushing the range from 10^2656
to 10^24607 moved the cutoff from 200,000 to 1.92 million. No finite range closes the gap.

## Reproduce

```
python3 check_smooth_combined.py          # about 4 min on 4 cores; needs gcc
python3 check_smooth_combined.py --full   # also reruns the 17-adic lift, about 25 min with gmpy2
```

Written with AI assistance (Claude). Please check before citing.
