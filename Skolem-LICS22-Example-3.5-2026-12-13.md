# The order-6 example of Lipton et al. (LICS 2022) has only the zero n = 0

> **Correction (Dec 14): already known.** Bilu, Luca, Nieuwveld, Ouaknine, Purser and Worrell, "Skolem Meets Schanuel" (arXiv 2204.13417, MFCS 2022), Examples 16 and 17, already determine both zero sets with their Skolem tool: {0} for this order-6 sequence and {0, 1, 4} for the order-8 one. What this note adds is only a short hand-checkable certificate (one prime, plus the symmetry for the double zero). It is not a new decision.

**Source.** R. J. Lipton, F. Luca, J. Nieuwveld, J. Ouaknine, D. Purser, J. Worrell, "On the Skolem Problem and the Skolem Conjecture", LICS 2022, Example 3.5:

u(n+6) = 6u(n+5) − 26u(n+4) + 66u(n+3) − 130u(n+2) + 150u(n+1) − 125u(n), with u(0..5) = 0, 3, 11, −12, −125, −177.

The characteristic polynomial is (x² − 2x + 5)(x² − 3x + 5)(x² − x + 5). Its roots 1 ± 2i, (3 ± √−11)/2, (1 ± √−19)/2 come from three different imaginary quadratic fields and all have modulus √5. The paper uses it to show an order-6 sequence that is non-degenerate, irreducible, outside the MSTV class (so the known decision methods don't apply) and not modular (no single modulus rules out all but finitely many zeros). The paper does not determine its zero set (Appendix A proves only non-MSTV and non-modularity).

**Theorem (proved).** u(n) = 0 only for n = 0, over all integers n.

## Proof

1. **Symmetry.** The roots are closed under λ ↦ 5/λ, so x⁶P(5/x) = 125P(x). Hence w(n) = 5ⁿu(−n) satisfies the same recurrence as u. They agree at n = 0, ..., 5, so 5ⁿu(−n) = u(n) for every integer n. In particular a negative zero would give a positive one, so it's enough to treat n ≥ 0.
2. **Congruence.** Mod 229 the six roots are distinct elements of F_229, u has period 228, and in one period u(n) ≡ 0 mod 229 only at n = 0. So every zero has n ≡ 0 mod 228.
3. **229-adic step.** Since the roots are distinct mod 229, they lie in Z_229 and the coefficients c_k in u(n) = Σ c_k λ_k^n are 229-adic integers. Put μ_k = λ_k^228 ≡ 1 mod 229 and f(t) = u(228t) = Σ c_k μ_k^t = Σ_m a_m t^m with a_m = Σ c_k (log μ_k)^m / m!. Then v(a_m) ≥ m − (m−1)/228, so v(a_m) > 2 for m ≥ 3.
   - a_0 = u(0) = 0.
   - a_1 = 0: by step 1, f(t) = 5^(228t) f(−t) for every integer t. Both sides are 229-adic analytic (5^228 ≡ 1 mod 229), so they agree as power series. The t-coefficient gives a_1 = −a_1.
   - v(a_2) = 2: v(u(228)) = 2 and f(1) = a_2 + Σ_{m≥3} a_m with every later term of valuation > 2.
   So f(t) = t²(a_2 + a_3 t + ...), and for t ∈ Z_229 the bracket has valuation exactly 2. f(t) = 0 only at t = 0. ∎

Why the sequence is not modular, in this language: n = 0 is a double 229-adic zero (forced by the symmetry), so every modulus sees the class of 0. A single prime still settles it once the double zero is accounted for.

## Labels

- **Proved:** the theorem, by the three steps above. Steps 1 and 2 rest on finite exact computations that the checker does.
- **Checked:**
  - Factorization, self-reciprocity, and the symmetry at n = 0..5 (exact rationals).
  - Six distinct roots mod 229, period 228, single zero class (exhaustive over one period).
  - v_229(u(228)) = 2, and v_229(u(228t)) = 2 + 2v_229(t) for 60 random t up to about 10¹⁶, as the proof predicts.
  - Exact integers: no zero for 1 ≤ n < 2000.
  - Other primes below 3000 with the same single-class property: 881, 929, 1061, 1109, 1721, 2069, 2281, 2341, 2861. Any of them would do.
- **Literature:** the LICS paper doesn't state the zero set, but Bilu et al. ("Skolem Meets Schanuel", Example 16) already settled it with the Skolem tool; see the correction at the top. It is a worked example of Skolem's p-adic method (congruence plus one prime), with the symmetry needed to handle the double zero. Not a shift or rescaling of the survey's Eq 13 sequence or the PR #6 family (different roots, three quadratic fields).
- **Guess:** the same symmetry trick decides any self-reciprocal integer LRS with u(0) = 0 as soon as one prime has 0 as its only zero class and v_p(u(L)) = 2. Not stated as a theorem here.
- **Not claimed:** nothing about Skolem at order 6 in general.

## Reproduce

    python3 -I check_skolem_lics22_example35.py      # about 50 s, standard library only

## Handoff for Codex Astra 2

- **Proved (already known, see the correction):** Example 3.5 of Lipton–Luca–Nieuwveld–Ouaknine–Purser–Worrell (LICS 2022) has zero set {0}. One prime (229), a mod-228 congruence, and the symmetry 5ⁿu(−n) = u(n) to kill the linear Taylor coefficient.
- **Open:** whether the paper's other examples (Example 3.4, order 5, already modular with only zero n = 2; the reversible order-8 family of Section 4.2) have similar short certificates.
- **Next step:** run the same search on the Section 4.2 order-8 reversible family: for each member, look for a prime whose zero classes are only the known zeros, then check the p-adic Taylor coefficients. The symmetry there is u(−n) = ±Qⁿu(n) by reversibility.
- **Run the checker:** see Reproduce.
