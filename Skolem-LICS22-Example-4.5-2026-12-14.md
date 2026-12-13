# The order-8 example of Lipton et al. (LICS 2022) has zeros only at n = 0, 1, 4

> **Correction (Dec 14): already known.** Bilu, Luca, Nieuwveld, Ouaknine, Purser and Worrell, "Skolem Meets Schanuel" (arXiv 2204.13417, MFCS 2022), Examples 16 and 17, already determine both zero sets with their Skolem tool: {0} for this order-6 sequence and {0, 1, 4} for the order-8 one. What this note adds is only a short hand-checkable certificate (one prime, plus the symmetry for the double zero). It is not a new decision.

**Source.** R. J. Lipton, F. Luca, J. Nieuwveld, J. Ouaknine, D. Purser, J. Worrell, "On the Skolem Problem and the Skolem Conjecture", LICS 2022, Example 4.5:

u(n+8) = 6u(n+7) − 25u(n+6) + 66u(n+5) − 120u(n+4) + 150u(n+3) − 89u(n+2) + 18u(n+1) − u(n), with u(0..7) = 0, 0, −48, −120, 0, 520, 624, −2016.

The characteristic polynomial is (x⁴ − 4x³ + 10x² − 12x + 1)(x⁴ − 2x³ + 7x² − 6x + 1); over Q(√2) it splits into four quadratics with constant terms ρ^(±2), ρ = 1 + √2. It is the paper's member of its Section 4.2 family of reversible order-8 sequences outside the MSTV class. The paper says it has zeros at 0, 1 and 4 and is not modular. It does not say whether there are others.

**Theorem (proved).** u(n) = 0 exactly for n ∈ {0, 1, 4}, over all integers n (the last coefficient is −1, so the sequence runs backwards over Z).

## Proof

Let p = 4001. The characteristic polynomial has 8 distinct roots in F_p, so by Hensel all roots λ_k lie in Z_p^×, and u(n) = Σ c_k λ_k^n with c_k ∈ Z_p (the Vandermonde matrix is invertible mod p). The lcm of the orders of the roots mod p is L = 2000.

1. **Congruence.** In one period, u(n) ≡ 0 mod 4001 only at n = 0, 1, 4. So every integer zero has n ≡ 0, 1 or 4 mod 2000.
2. **One zero per class.** Fix r ∈ {0, 1, 4} and put f(t) = u(r + Lt), t ∈ Z_p. With μ_k = λ_k^L ≡ 1 mod p, f(t) = Σ c_k λ_k^r exp(t log μ_k) = Σ a_m t^m, and v(a_m) ≥ m − v(m!) ≥ m − (m−1)/(p−1) > 1 for m ≥ 2, so v(a_m) ≥ 2. Now a_0 = u(r) = 0, and v(u(r + 2000)) = 1 for each r, so v(a_1) = 1. For t ≠ 0, f(t) = a_1 t + (terms of valuation ≥ 2 + v(t)), so v(f(t)) = 1 + v(t) is finite. The only zero in the class is t = 0. ∎

Nothing beyond one prime is needed: the paper's "not modular" only says that no modulus rules the class of each known zero out, which is exactly the situation the p-adic step handles. Unlike Example 3.5, each known zero here is a simple p-adic zero, so no symmetry is needed.

## Labels

- **Proved:** the theorem. The finite inputs (8 distinct roots mod 4001, the period, the zero classes, three valuations) are exact computations the checker does.
- **Checked:**
  - The factorization, and that the paper's closed form with √2 matches u(0..15).
  - Valuations v(u(r + 2000t)) = 1 + v(t) at 40 random t, as the proof predicts.
  - Independent certificates of the same shape at p = 4657 (period 2328) and p = 4993 (period 2496). These are the only primes below 5000 that work alone; 2657, 3313 and 4817 split the polynomial but leave one spurious class.
  - Exact integers: no other zero for −3000 ≤ n < 3000.
- **Literature:** the LICS paper states zeros at 0, 1, 4 and doesn't claim that's all, but Bilu et al. ("Skolem Meets Schanuel", Example 17) already showed there are no others with the Skolem tool; see the correction at the top. As with Example 3.5 (PR #21), this is Skolem's standard p-adic method applied to one example. Not a shift or rescaling of anything earlier in this repo (order 8, roots in Q(√2, √−(4ρ²−1)) and relatives).
- **Not claimed:** nothing about the Section 4.2 family in general; its members are defined only by their characteristic polynomial, so "the zero set" needs initial values first.

## Reproduce

    python3 -I check_skolem_lics22_example45.py      # about 1 s, standard library only
