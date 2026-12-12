# The new hard preset is decided by 5 and 13 alone, and both local anchors are irrational

Preset (SKOLEM tool, "New Hard order-6"): u(n) = n + 2 Re((4+i) X^n) + 68 Re(Y^n) with X = −4+7i and Y = 8+i, giving 76, 499, 4134, … . PR #7 shows any zero has n ≡ 4 mod 48. PR #8 shows a zero exists iff the 17-adic candidate is a nonnegative integer. PR #10 shows the 23-style anchor fails at every prime except 5 and 13, unless a sister sequence has a huge zero. This note handles 5 and 13, which PR #10 left out because there the roots aren't units. It also shows those two primes alone decide whether a zero exists.

## Factorization

X = −(2−i)(3−2i) and Y = (2−i)(3+2i). Both share the prime 2−i over 5, and they carry conjugate primes over 13. So (2−i)^n divides X^n and Y^n, and (3−2i)^n divides X^n and conj(Y)^n.

Embed Q(i) in Q_5 with 2−i ↦ 0 (i ≡ 2 mod 5), and in Q_13 with 3−2i ↦ 0 (i ≡ 8 mod 13). Define

    H5(n)  = n + (4−i) conj(X)^n + 34 conj(Y)^n   (in Q_5),
    H13(n) = n + (4−i) conj(X)^n + 34 Y^n         (in Q_13).

Then u(n) ≡ H5(n) mod 5^n and u(n) ≡ H13(n) mod 13^n, because the dropped terms are divisible by (2−i)^n or (3−2i)^n, and u(n) is rational.

## Theorem A (proved): an exact two-prime test

On the zero branch n ≡ 4 mod 48, the two surviving roots in each embedding are units. Their Teichmüller parts are fixed by n mod 4 and n mod 12. So H5 and H13 extend to 5-adic and 13-adic analytic functions on that branch, with derivative 1 + O(p). Each therefore has exactly one zero, ζ5 ∈ Z_5 and ζ13 ∈ Z_13. Also v_p(H_p(n)) = v_p(n − ζ_p) for n on the branch.

**For n ≥ 4 with n ≡ 4 mod 48, u(n) = 0 if and only if**

    v_5(n − ζ5) ≥ m   and   v_13(n − ζ13) ≥ m,   where m = ⌈n/2⌉ + 2.

*Proof.* If both hold, then since m ≤ n, 5^m and 13^m divide the integer u(n), so 65^m | u(n). But |u(n)| < 77·65^(n/2) < 65^m, so u(n) = 0. The converse is immediate. ∎

So every other prime is redundant. The 2-adic, 3-adic, 17-adic and all other conditions follow from these two plus size. A zero is exactly a positive integer that approximates ζ5 and ζ13 simultaneously to about half its own length in digits.

## Theorem B (proved): ζ5 and ζ13 are irrational

If ζ5 or ζ13 were rational, say a/b, the size argument would force b·n = a for any large zero n. That would settle the preset outright. It doesn't happen:

- **Integer points.** At an integer x the branch value is x + (4−i)conj(X)^x ξ1 + 34 Z^x ξ2, with ξ roots of unity and Z = conj(Y) or Y. This is an identity in a cyclotomic field, so take complex absolute values. For x ≥ 0, |(4−i)conj(X)^x ξ1 + 34 Z^x ξ2| ≥ (34 − √17)·65^(x/2) > x. For x = −1 the same bound gives (34 − √17)/√65 > 1. For x ≤ −2 the sum is at most (34 + √17)/65 < 2. None vanishes.
- **Fractional points.** conj(X) = −(2+i)(3+2i), conj(Y) = (2+i)(3−2i) and Y = (2−i)(3+2i) each have valuation 1 at one prime over 5 and one over 13, and 0 at the conjugate over 5. So PR #9's radical exclusion applies: no b-th root (b > 1) of a root-of-unity multiple of their a-th powers lies in a cyclotomic field. Taking the relative trace then forces x = 0, a contradiction.

## What this means

- **Proved:** Theorems A and B. Together with PR #10, no rational p-adic anchor exists at any prime, except for PR #10's sister-zero case at primes other than 5 and 13. So the route behind the main Eq (13) proof is closed for this preset everywhere.
- **Proved reformulation:** the preset has a zero iff some n ≡ 4 mod 48 is within 5^(−⌈n/2⌉−2) of ζ5 and within 13^(−⌈n/2⌉−2) of ζ13. This is a simultaneous p-adic Diophantine approximation problem for two irrational numbers. Settling it unconditionally would need a p-adic irrationality measure (Baker-type lower bound) for zeros of exponential polynomials with a linear term. As far as I know, the literature has no such bound.
- **Computer-checked (exact):** the factorizations, u ≡ H_p mod p^n for n < 120, unique digit-by-digit lifts of ζ5 and ζ13 to 200 digits, valuation agreement on every n ≡ 4 mod 48 in (196, 20000), and the size constants.
- **Guess:** heuristically a random n meets the test with probability about 65^(−n/2), so no zero is expected. PR #7 already excludes n < 10^1200.

This does not decide the preset and says nothing about general Skolem.

Reproduce (about 10 seconds, standard library only):

    python3 -I check_skolem_new_hard_two_prime.py
