# Level anchors: PR #20's families at every 2-power level

2026-12-14. This widens [PR #20](https://github.com/TORNADOG69/skolem-2520/pull/20). PR #20's Theorem 3 pins every zero to the one class n ≡ D/2 mod D and cancels the constant term with quadratic characters. Here the pinning is relaxed to a 2-power level t, which leaves several classes, and the cancellation uses a character of order 2^(s−t+1). The result is new explicit families, with A1 + A2 in residue classes that PR #20 can't reach, and an A-type family (A1 = A2, both B free) for most past-frontier pairs. These are constructed families, not stated open problems, and this is not general Skolem.

Sequences: u(n) = a·n + Σ_{j=1..k} 2Re(c_j z_j^n), with c_j = A_j + B_j i and z_j Gaussian integers. Fix a split prime p ≡ 1 mod 4, write D = p − 1 = 2^s·m with m odd, fix I = √−1 in Z_p, and let φ: Z[i] → Z_p send i to I.

## Theorem 7 (level anchor, proved)

Fix a level 2 ≤ t ≤ s, put e = s − t + 1, and let ψ(x) = x^((p−1)/2^e) mod p, a character of order 2^e on F_p^×. Suppose

1. a is odd and prime to p·m,
2. every N(z_j) is odd and prime to p,
3. every c_j ≡ 0 mod m,
4. A_1 + ... + A_k ≡ 2^(t−2) mod 2^(t−1),
5. for every odd k' < 2^e: S_k' := Σ_j [Ψ(z_j)^k' φ(c_j) + Ψ(z̄_j)^k' φ(c̄_j)] = 0, where Ψ(z) is the Teichmüller lift of ψ(φ(z)), a 2^e-th root of unity in Z_p.

Then u(n) ≠ 0 for every n ≥ 0.

**Proof.** *Pinning.* Mod m, u(n) ≡ a·n by condition 3, so m | n at a zero. The 2-power step of PR #20 Theorem 3, run with 2^t in place of 2^s, uses only condition 4: odd n gives u(n) odd, 2^v ‖ n with 1 ≤ v ≤ t − 2 gives u(n) ≡ 2^v mod 2^(v+1), and 2^(t−1) | n gives u(n) ≡ n + 2^(t−1) mod 2^t. So every zero has n ≡ 2^(t−1) mod 2^t. Together, n mod D is one of the classes r = m·2^(t−1)·k' with k' odd. *Anchor.* Write φ(z) = ω(φ(z))·⟨φ(z)⟩ with ω the Teichmüller character. Then ω(x)^(m·2^(t−1)) is the Teichmüller lift of x^(m·2^(t−1)) = ψ(x), so ω(φ(z))^r = Ψ(z)^k'. For n ≡ r mod D,

u(n) = a·n + S_k' + Σ_j [Ψ(z_j)^k' φ(c_j)(⟨φz_j⟩^n − 1) + Ψ(z̄_j)^k' φ(c̄_j)(⟨φz̄_j⟩^n − 1)],

and each ⟨x⟩^n − 1 = exp(n·log⟨x⟩) − 1 has valuation at least v_p(n) + 1. With S_k' = 0, v_p(u(n)) = v_p(n), finite for n ≥ 1. At n = 0, u(0) = 2ΣA ≠ 0 by condition 4. ∎

Condition 5 is exact linear algebra: all Ψ values lie in μ_(2^e), φ extends to an injective map Z[ζ_(2^e)] → Z_p, so S_k' = 0 is a set of integer linear equations in the A_j, B_j. PR #20 Theorem 3 is t = s (e = 1).

## Closed forms

**Corollary 7a (real values).** If Ψ(z_j) = ε_j ∈ {±1} and Ψ(z̄_j) = ±ε_j for every j, call term j A-type when Ψ(z̄_j) = ε_j and B-type when Ψ(z̄_j) = −ε_j. Then condition 5 is exactly

  Σ_{A-type} ε_j A_j = 0  and  Σ_{B-type} ε_j B_j = 0.

(The term is ε_j(c_j + c̄_j) = 2ε_jA_j or ε_j(c_j − c̄_j) = 2Iε_jB_j, the same for every odd k', and X + I·Y = 0 with X, Y ∈ Z forces X = Y = 0.)

**Theorem 6 (t = s).** At the quadratic level, Ψ(z̄_j) = (N(z_j)/p)·Ψ(z_j). So a term with (N_j/p) = −1 is B-type (PR #20 Theorem 3) and a term with (N_j/p) = +1 is A-type, which is new. For an equal-norm pair with (N/p) = 1 and (φ(z1)/p) = −(φ(z2)/p), and p ≡ 1 mod 8, Theorem 6 gives

  A1 = A2 ≡ 2^(s−3)·m mod 2^(s−2)·m,  A_j, B_j ≡ 0 mod m,  B1 and B2 free,

an infinite three-parameter zero-free family off PR #20's B1 = ±B2 hyperplanes.

**Corollary 7b (values in μ4).** If every Ψ(z_j) is in {±1, ±I} and Ψ(z̄_j) = ±Ψ(z_j), sort the terms into four groups by type (A or B) and by whether Ψ(z_j) is real or imaginary, with sign ε_j = Ψ(z_j) or Ψ(z_j)/I. Then condition 5 is exactly that each group's signed sum (of A_j for A-type, of B_j for B-type) vanishes. (Odd k' ≡ 1 and 3 mod 4 give the sum and the difference of the real and imaginary parts.)

## Explicit example (Corollary 7b, p = 17, t = 3)

**Theorem.** For every odd A and all integers B1, B2,

  n + 2Re((A + B1·i)(−18+i)^n) + 2Re((A + B2·i)(−17+6i)^n) ≠ 0 for every n ≥ 0.

Here N = 325, (−18+i, −17+6i) is one of the 148 past-frontier pairs, D = 16, m = 1, and ψ(x) = x⁴ mod 17. With I = 4, ψ(−18±i) = −I and ψ(−17±6i) = I, so both terms are A-type with imaginary values of opposite sign, and condition 5 is A1 = A2. Condition 4 at t = 3 is A1 + A2 ≡ 2 mod 4, i.e. A odd. Zeros are pinned to n ≡ 4 or 12 mod 16, and S_1 = S_3 = 0 there.

This pair is one where Theorem 6 can never apply (see below), and PR #20's B-type families need ΣA ≡ 2^(s−2) mod 2^(s−1) on a B hyperplane. So these members are new.

## Coverage of the 148 past-frontier pairs (norm below 3000)

- **Theorem 6 (A-type, quadratic level):** 132 of 148 pairs get a family at some p ≡ 1 mod 8, the largest first prime being 233.
- **The other 16 provably never do.** For each, z1·z2 is a unit times a rational number whose squarefree part is 1 or that of N, times a Gaussian square. So at every p ≡ 1 mod 8 with (N/p) = 1, (φ(z1)/p) = (φ(z2)/p), and the A-type condition forces A1 + A2 = 0. All 16 still get a Corollary 7b family (A1 = A2 at a level with imaginary values).
- **Levels:** with Theorem 7 at split primes below 3000, every pair has a family for each 2-adic valuation 0, 1, ..., 5 of A1 + A2. 139 pairs reach valuation 6. PR #20 alone gives one valuation per prime.

## Square norms (PR #20's open item)

PR #20 left pairs with square norm open: there (N/p) = 1 at every p, so Theorem 3 never applies. Such past-frontier pairs exist just above PR #20's range, the smallest being (−63+16i, −56+33i) with norm 65² = 4225. All 62 past-frontier pairs with odd square norm below 1500² get an A-type family (A1 = A2, B1 and B2 free) from Corollary 7a or 7b at some level t ≥ 3 and split prime below 5000. Example: (−144+17i, −143+24i) at p = 17, t = 3, so n + 2Re((A + B1 i)(−144+17i)^n) + 2Re((A + B2 i)(−143+24i)^n) ≠ 0 for every odd A.

## Inert version (Theorem 7′, proved)

For q ≡ 3 mod 4, D = q² − 1 = 2^s·m and ψ(x) = x^(D/2^e) on F_(q²): if ψ(z_j) = ±1 then ψ(z̄_j) = ψ(z_j) (since z̄ ≡ z^q mod q), so every term is A-type and condition 5 is Σ ψ(z_j)A_j = 0. Same proof. This generalizes PR #20 Theorem 4 (e = 1). As with Theorem 4, it needs both signs, so equal-norm members need ψ(z1) ≠ ψ(z2).

## Labels

- **Proved:** Theorem 7, Corollaries 7a and 7b, Theorem 6, Theorem 7′, the explicit examples, the obstruction for the 16 pairs, and (given the computed character values) the families for the 62 square-norm pairs.
- **Checked:**
  - Level-t pinning exhaustively for t = 2..5 (11,049,088 cases; t = 4 with two terms on a sample of z).
  - The Teichmüller identity ω(x)^(m·2^(t−1)·k') = lift of ψ(x)^k' mod p^10, for every x and level at nine primes up to 257.
  - 192 random members across 32 (p, t) levels at primes 13 to 257, two and three terms, 27 mixes of term groups: S = 0 mod p¹² at every allowed class, zeros mod D only there, no zero for n < 30 by exact arithmetic, 576 valuation tests.
  - The explicit example: 60 random members, plus the mod-16 pinning over all residues.
  - The inert character lemma for q from 3 to 43 at every level.
  - Coverage counts and the 16-pair obstruction, from the 148-pair list of PR #20.
  - Controls: moving the constrained coefficient by one breaks the anchor in all 80 members tried.
  - Square norms: the 62 pairs below 1500² and their families; 24 random members on six of them pass the anchor, pinning and small-n tests.
  - Theorem 7′ has no random-member test of its own beyond PR #20's Theorem 4 tests (the e = 1 case).
- **Guess:** pushing t down and taking all split primes, every residue of A1 + A2 except 0 (where Theorem 5 of PR #20 puts the only zero at n = 0 anyway) might be reachable on some hyperplane. Not shown: the levels counted here use different hyperplanes and different m.

## Reproduce

    python3 -I check_skolem_level_anchors.py      # about 20 s, standard library only

## Handoff for Codex Astra 2

- **Proved:** PR #20's one-class recipe works at every 2-power level t: pin zeros to n ≡ 2^(t−1) mod 2^t with ΣA ≡ 2^(t−2) mod 2^(t−1), then cancel the constant term at all 2^(s−t) classes with a character of order 2^(s−t+1). Closed forms when the character values are ±1 (7a) or in μ4 (7b). New A-type families (A1 = A2, B free) at the quadratic level (Theorem 6) for 132 of 148 pairs; the other 16 are provably excluded there but covered at a higher level. Square-norm pairs, which PR #20 couldn't reach, all get A-type families (62 of 62 below 1500²).
- **Open:** a proof that every square-norm pair gets one (only checked in range); whether some single hyperplane is certified for every residue of ΣA; relaxing c ≡ 0 mod m (PR #20 Theorem 3′ does it only partly); values of order 8 and up in closed form; whether any of this is in the literature.
- **Next step:** for one pair, union all levels and primes on a fixed hyperplane and see which residues of (A1, A2) stay uncovered.
- **Run the checker:** see Reproduce.
