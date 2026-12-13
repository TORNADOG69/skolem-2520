# Two explicit zero-free families: one congruence plus one anchor

PR #19 found infinite zero-free families by computer search, prime by prime. Looking at why the families at p = 13, 29, 37 exist (quadratic characters at the middle class) gives two families that need no search at all. Each has a two-paragraph proof, works for any number of terms, and covers past-frontier root pairs.

Sequences: u(n) = a·n + Σ_{j=1..k} 2Re(c_j z_j^n), with c_j = A_j + B_j i and z_j Gaussian integers, N(z_j) = |z_j|².

## Theorem 1 (p = 5, proved)

Fix i ↦ 2 in Z_5 and write φ for the map Z[i] → Z_5. Let ε_j = (φ(z_j) / 5), a Legendre symbol. Suppose

1. a is odd and 5 ∤ a,
2. every N(z_j) is odd and N(z_j) ≡ 2 or 3 mod 5,
3. A_1 + ... + A_k is odd,
4. ε_1 B_1 + ... + ε_k B_k = 0.

Then u(n) ≠ 0 for every n ≥ 0.

Condition 4 doesn't depend on the choice i ↦ 2: the other choice swaps φ(z_j) with φ(z̄_j), and by condition 2 that flips every ε_j.

**Example.** For all integers A1, A2, B with A1 + A2 odd,

n + 2Re((A1 + Bi)(−19+4i)^n) + 2Re((A2 − Bi)(−16+11i)^n) ≠ 0 for every n ≥ 0.

Here N = 377 = 13·29 ≡ 2 mod 5, ε1 = ε2 = 1, and (−19+4i, −16+11i) is one of the 11 past-frontier pairs of PR #14 (4 dominant roots at every place dividing 377). 76 of the 441 sequences that PR #14 listed for this pair lie in this family.

**Proof.**

*Step 1: zeros sit in n ≡ 2 mod 4.* If n is odd, u(n) ≡ a·n is odd. If n is even: odd norm means z² ≡ 1 mod 2, so z^n ≡ 1 mod 2 and Re(c z^n) ≡ A mod 2. Then u(n) ≡ a·n + 2(A_1+...+A_k) ≡ a·n + 2 mod 4, which is 0 only for n ≡ 2 mod 4.

*Step 2: no zero with n ≡ 2 mod 4.* Let ω be the Teichmüller character on Z_5^×, so x = ω(x)⟨x⟩ with ⟨x⟩ ≡ 1 mod 5. For x a 5-adic unit, ω(x)² = (x/5). Since φ(z_j)φ(z̄_j) = N(z_j) and (N(z_j)/5) = −1, the two characters are opposite: (φ(z̄_j)/5) = −ε_j. For n ≡ 2 mod 4, ω(·)^n = ω(·)² and

u(n) = a·n + S + Σ_j [φ(c_j)ε_j(e^{nℓ_j} − 1) − φ(c̄_j)ε_j(e^{nℓ̄_j} − 1)],

where ℓ = log⟨φ(z)⟩ ≡ 0 mod 5 and S = Σ_j ε_j(φ(c_j) − φ(c̄_j)) = 2φ(i) Σ_j ε_j B_j = 0 by condition 4. Each e^{nℓ} − 1 = Σ_{m≥1} (nℓ)^m/m! has valuation at least v_5(n) + 1. So u(n) = n·(a + 5w) with w ∈ Z_5, and v_5(u(n)) = v_5(n), which is finite for n ≥ 1.

n = 0 gives u(0) = 2(A_1+...+A_k), odd times 2, so not 0. ∎

This is PR #18's joint anchor theorem at p = 5, D = 4, r = 2, with the anchor condition solved in closed form, plus a mod 4 congruence that does the class pinning which PR #19 did by search.

## Theorem 2 (p = 3, proved)

Let ε_j = (N(z_j) / 3). Suppose

1. a is odd and 3 ∤ a,
2. every N(z_j) is odd and prime to 3,
3. A_1 + ... + A_k ≡ 2 mod 4,
4. ε_1 A_1 + ... + ε_k A_k = 0.

Then u(n) ≠ 0 for every n ≥ 0.

Condition 4 with condition 3 needs both values of ε_j to occur, so it needs at least two different norms. For example, z1 = 2+i (N = 5, ε = −1) and z2 = 3+2i (N = 13, ε = 1) with A1 = A2 odd and any B1, B2.

**Proof.** *Step 1: zeros sit in n ≡ 4 mod 8.* Odd norm gives z⁴ ≡ 1 mod 4. If n is odd, u(n) is odd. If n ≡ 0 mod 4, Re(c z^n) ≡ A mod 4 and u(n) ≡ n + 2ΣA ≡ n + 4 mod 8, zero only for n ≡ 4 mod 8. If n ≡ 2 mod 4, Re(c z^n) ≡ A mod 2, so the sum T = ΣRe(c_j z_j^n) is even and u(n) ≡ n + 2T is 2 or 6 mod 8, never 0. *Step 2:* 3 is inert, so work in Z_3[i] with residue field F_9. The norm map F_9 → F_3 is x ↦ x⁴, so ω(z)⁴ = (N(z)/3) = ε, and the same for z̄. For n ≡ 4 mod 8 the constant term is S = Σ_j ε_j(c_j + c̄_j) = 2Σ ε_j A_j = 0, and the same expansion as above gives v_3(u(n)) = v_3(n). n = 0: u(0) = 2ΣA ≡ 4 mod 8. ∎

Theorem 2 needs two different norms, so its members have a dominant pair of largest norm and are generally inside the known-decidable region. Theorem 1 is the one that reaches past the frontier.

## Labels

- **Proved:** Theorems 1 and 2, for any number of terms k, by the short proofs above. They use only Teichmüller lifts and a congruence, and they reprove PR #18's anchor step in the case used.
- **Checked:**
  - The congruence steps, exhaustively: mod 4 for k ≤ 3 (541,184 cases), mod 8 for k ≤ 2 (2,101,248 cases).
  - The character facts, exhaustively mod p for p = 5, 13, 17, 29, 37, and z⁴ = (N(z)/3) in F_9.
  - 180 random members of Theorem 1 (k = 1, 2, 3) and 120 of Theorem 2 (k = 2, 3), coefficients up to 10⁶: anchor sum 0 mod p¹², zeros mod 4 (or 8) only in the anchor class, no zero for n < 60 by exact arithmetic, 1,500 valuation tests.
  - Controls: changing A1 by one or B1 by one breaks the hypotheses every time.
  - Of the 148 past-frontier equal-norm root pairs with norm below 3000, Theorem 1 gives a three-parameter zero-free family for 25 (norm odd and ≡ 2 or 3 mod 5).
- **Not claimed:** these are constructed families. Nothing here is an instance stated as open in the literature, and the hard preset (PRs #7–#13, #15) is untouched: both its roots −4+7i and 8+i have norm 65, divisible by 5, so Theorem 1 doesn't apply, and equal norms rule out Theorem 2, and no anchor exists for it below 3,000 (#18).
- **Guess:** the same idea (a 2-power congruence that pins zeros to the middle class, plus the quadratic-character anchor) should give a family at other primes with D a power of 2 times something small. Only p = 3 and 5 are done.

## Reproduce

    python3 -I check_skolem_mod5_family.py      # a few seconds

## Handoff for Codex Astra 2

- **Proved:** Theorems 1 and 2 above. Theorem 1 gives explicit three-parameter zero-free families on past-frontier root pairs, e.g. n + 2Re((A1+Bi)(−19+4i)^n) + 2Re((A2−Bi)(−16+11i)^n) for A1 + A2 odd.
- **Open:**
  - Pairs with N ≡ ±1 mod 5 (123 of the 148 below norm 3000). PR #19's search finds families for them at p = 13, 29, 37, but there the class pinning is by computer.
  - A congruence that pins zeros to class (p−1)/2 mod p−1 for p = 13 (D = 12 needs mod 3 too) by hand, like Step 1 here.
- **Next step:** do Step 1 for D = 12: find conditions on c mod 6 and z mod 12 so that u ≡ 0 mod 12 forces n ≡ 6 mod 12; then Theorem 1's argument at p = 13 with (N/13) = −1 should go through unchanged.
- **Run the checker:** see Reproduce. It is standalone (standard library only).
