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

## Theorem 9 (every past-frontier pair, exact level, proved)

This closes PR #20's square-norm item for good and explains the 132/16 split above.

**Structure lemma.** Let (z1, z2) be past-frontier: equal norm N, the four roots z1, z̄1, z2, z̄2 pairwise non-associate, and no Gaussian prime dividing three or more of them. Then N is odd, every prime p | N is ≡ 1 mod 4, and if p^v ‖ N with p = ππ̄, each z_j is divisible by exactly one of π, π̄, to the power v. *Proof.* 1+i or an inert prime dividing N would divide all four roots. If π and π̄ both divided z1, then π would divide z1 and z̄1, so neither z2 nor z̄2, which forces p ∤ N(z2). ∎

Call p | N *agreeing* if z1 and z2 are divisible by the same one of π, π̄, and *disagreeing* otherwise. Both kinds occur (all agreeing means z2 ~ z1, all disagreeing means z2 ~ z̄1). Let g₊ and g₋ be the gcd of v_p(N) over agreeing and disagreeing primes.

**Theorem 9.** For e ≥ 1, write ψ_e(x) = x^((p−1)/2^e) on F_p. The following are equivalent:

1. there is a split prime p ≡ 1 mod 2^(e+2), p ∤ N, with ψ_e(z_j) = ψ_e(z̄_j) for j = 1, 2 and ψ_e(z1) = −ψ_e(z2);
2. there are infinitely many such primes;
3. 2^e divides neither g₊ nor g₋.

So the least such level is e* = 1 + max(v₂(g₊), v₂(g₋)), and every level e ≥ e* works.

At each such p, with D = p − 1 = 2^s·m and t = s − e + 1 ≥ 3, Theorem 7 applies with every value of ψ_e (not only μ4): with ζ = Ψ(z1) (Teichmüller lift of ψ_e(z1)) and odd k the constant term at an allowed class is S_k = ζ^k(φ(c1) + φ(c̄1)) + (−ζ)^k(φ(c2) + φ(c̄2)) = 2ζ^k(Re c1 − Re c2), which vanishes when Re c1 = Re c2. So

  u(n) = a·n + 2Re(m(A + B1 i)·z1^n) + 2Re(m(A + B2 i)·z2^n) ≠ 0 for every n ≥ 0,

for every a odd and prime to pm, every B1, B2, and every A ≡ 2^(t−3) mod 2^(t−2).

**Proof.**
- *(1 ⇒ 3).* Fix such a p and the map φ: Z[i] → F_p, i ↦ I. Put χ(x) = ψ_e(φ(x)) on the group generated by i and the Gaussian primes dividing N. χ(i) = I^((p−1)/2^e) = 1 since 4 | (p−1)/2^e. Write χ(π) = ζ₀^(x_π) for a generator ζ₀ of μ_(2^e)(F_p). By the lemma, at an agreeing p the exponent contributes v·x_π to z1 and z2 and v·x_π̄ to z̄1 and z̄2; at a disagreeing p it contributes v·x_π to z1 and z̄2 and v·x_π̄ to z̄1 and z2 (π the one dividing z1). With P, P′, Q, Q′ the sums of v·x_π, v·x_π̄ over agreeing and over disagreeing primes, the conditions read P + Q ≡ P′ + Q′, P + Q′ ≡ P′ + Q and Q − Q′ ≡ 2^(e−1) mod 2^e. These give Σ₊ v_p(x_π − x_π̄) ≡ Σ₋ v_p(x_π − x_π̄) ≡ 2^(e−1) mod 2^e, which needs 2^e ∤ g₊ and 2^e ∤ g₋.
- *(3 ⇒ 2).* Pick exponents x_π̄ = 0 and x_π solving those two congruences (possible exactly when 2^e ∤ g₊, g₋); this χ satisfies all three conditions. Let F = Q(ζ_(2^(e+2))) ⊃ Q(i) and Γ the group generated by i and the primes dividing N. F/Q(i) is unramified away from 1+i, so an element of Γ that is a 2^e-th power in F has every valuation divisible by 2^e; and i = ζ_(2^(e+2))^(2^e) is one. So Γ ∩ F^(×2^e) = ⟨i⟩·Γ^(2^e), χ is trivial on it, and by Kummer theory χ is the action of some σ in Gal(F(Γ^(1/2^e))/F). By Chebotarev, infinitely many degree-one primes 𝔓 of F have Frobenius σ. For p = N𝔓 (so p ≡ 1 mod 2^(e+2)) and P = 𝔓 ∩ Z[i], Frobenius gives ψ_e(φ_P(x)) = χ(x) for x ∈ Γ. Drop the finitely many p | N. ∎

**Remarks.**
- e* = 1 is Theorem 6's quadratic level, so the 132/16 split is "g₊ and g₋ both odd" or not; equivalently z1·z2 ∉ ⟨i, N⟩·Q(i)^(×2).
- Square norms have every v_p even, so e* ≥ 2 and Theorem 6 can never reach them, which is exactly why PR #20 couldn't. Theorem 9 reaches all of them.
- Below 3000 and among square norms below 1500²: e* = 1 for 132 pairs, 2 for 70, 3 for 8.

**Checked (section 9 of the checker).** The structure lemma and the formula for e* on all 210 pairs (148 from PR #20 plus 62 square norms): a prime ≡ 1 mod 2^(e*+2) with the right values exists for each (largest first prime 2113), and none exists at level e* − 1 below 2·10^5 for any of the 78 pairs with e* ≥ 2. The same on 60 random past-frontier pairs built prime by prime with exponents up to 8 (e* up to 4, primes searched to 3·10^7). 76 random members at the found primes pass the anchor (S = 0 mod p¹² at every allowed class), the pinning, no zero for n < 12, and 228 valuation tests.

**Theorem 9′ (B-type, proved the same way).** At the same primes, ψ_e(z̄_j) = −ψ_e(z_j) for j = 1, 2 with ψ_e(z2) = ±ψ_e(z1) is possible exactly when 2^e fails to divide g₊ or fails to divide g₋, so the least level is e_B* = 1 + min(v₂(g₊), v₂(g₋)). (The same exponent congruences, with the 2^(e−1) moved to one side.) Then S_k = 2Iζ^k(Im c1 ± Im c2), so the family is: B2 = ∓B1, and A1, A2 free apart from m(A1 + A2) ≡ 2^(t−2) mod 2^(t−1). Every non-square past-frontier pair has e_B* = 1 (this is PR #20's Theorem 3); square norms have e_B* = 2 or more, and all 62 in range have e_B* = 2.

## Theorem 10 (which character patterns occur, any number of roots, proved)

The proofs of Theorems 9 and 9′ use nothing special about two terms. For any Gaussian integers w_1, …, w_r of odd norm (for us the roots z_j and z̄_j), let V be their exponent matrix over the Gaussian primes dividing them (units dropped). For e ≥ 1, a pattern (k_1, …, k_r) mod 2^e is the pattern of exponents of ψ_e(w_1), …, ψ_e(w_r) (with respect to a generator of μ_(2^e)) at some split prime p ≡ 1 mod 2^(e+2), p ∤ ∏N(w_l), if and only if it lies in the column space of V mod 2^e; and then it occurs at infinitely many such p. Necessity: χ = ψ_e∘φ is a homomorphism killing i. Sufficiency: Kummer theory over Q(ζ_(2^(e+2))) and Chebotarev, as in Theorem 9.

So for any number of terms, whether Theorem 7 gives a family for a given root set at level e is finite linear algebra mod 2^e: list the patterns in the column space, and for each, solve the linear conditions S_k = 0 on the c_j. No prime search is needed to decide existence; a search is only needed to name a prime.

**Checked (section 10).** 16 random three-root sets (inert primes and repeated factors allowed), e = 1 and 2: the set of patterns realized by primes below 2·10^5 (e = 1) or 3·10^6 (e = 2) equals the predicted subgroup exactly (sizes 16 to 1024). Section 9d checks Theorem 9′ on all 210 pairs (prime at e_B*, none at e_B* − 1 below 2·10^5) with 40 members.

## Inert version (Theorem 7′, proved)

For q ≡ 3 mod 4, D = q² − 1 = 2^s·m and ψ(x) = x^(D/2^e) on F_(q²): if ψ(z_j) = ±1 then ψ(z̄_j) = ψ(z_j) (since z̄ ≡ z^q mod q), so every term is A-type and condition 5 is Σ ψ(z_j)A_j = 0. Same proof. This generalizes PR #20 Theorem 4 (e = 1). As with Theorem 4, it needs both signs, so equal-norm members need ψ(z1) ≠ ψ(z2).

## Labels

- **Proved:** Theorem 7, Corollaries 7a and 7b, Theorem 6, Theorem 7′, the explicit examples, the obstruction for the 16 pairs, Theorem 9 with its structure lemma (every past-frontier pair, square norm or not, gets an A-type family at level e*), Theorem 9′ (B-type, level e_B*) and Theorem 10 (exact set of character patterns for any number of roots). Theorem 9 uses Kummer theory and Chebotarev only for the existence of primes; each family itself is certified by one explicit prime.
- **Checked:**
  - Level-t pinning exhaustively for t = 2..5 (11,049,088 cases; t = 4 with two terms on a sample of z).
  - The Teichmüller identity ω(x)^(m·2^(t−1)·k') = lift of ψ(x)^k' mod p^10, for every x and level at nine primes up to 257.
  - 192 random members across 32 (p, t) levels at primes 13 to 257, two and three terms, 27 mixes of term groups: S = 0 mod p¹² at every allowed class, zeros mod D only there, no zero for n < 30 by exact arithmetic, 576 valuation tests.
  - The explicit example: 60 random members, plus the mod-16 pinning over all residues.
  - The inert character lemma for q from 3 to 43 at every level.
  - Coverage counts and the 16-pair obstruction, from the 148-pair list of PR #20.
  - Controls: moving the constrained coefficient by one breaks the anchor in all 80 members tried.
  - Square norms: the 62 pairs below 1500² and their families; 24 random members on six of them pass the anchor, pinning and small-n tests.
  - Theorems 9, 9′ and 10: see their sections (210 listed pairs, 60 random pairs, 116 members, 16 random three-root sets).
  - Theorem 7′ has no random-member test of its own beyond PR #20's Theorem 4 tests (the e = 1 case).
- **Guess:** pushing t down and taking all split primes, every residue of A1 + A2 except 0 (where Theorem 5 of PR #20 puts the only zero at n = 0 anyway) might be reachable on some hyperplane. Not shown: the levels counted here use different hyperplanes and different m.

## Reproduce

    python3 -I check_skolem_level_anchors.py      # about 1 min, standard library only

## Handoff for Codex Astra 2

- **Proved:** PR #20's one-class recipe works at every 2-power level t: pin zeros to n ≡ 2^(t−1) mod 2^t with ΣA ≡ 2^(t−2) mod 2^(t−1), then cancel the constant term at all 2^(s−t) classes with a character of order 2^(s−t+1). Closed forms when the character values are ±1 (7a) or in μ4 (7b). New A-type families (A1 = A2, B free) at the quadratic level (Theorem 6) for 132 of 148 pairs; the other 16 are provably excluded there but covered at a higher level. Theorem 9: every past-frontier pair gets an A-type family, at the exact level e* = 1 + max(v₂(g₊), v₂(g₋)) read off from how z1 and z2 split the primes of N; this includes all square-norm pairs, which PR #20 couldn't reach. B-type families at level e_B* = 1 + min(v₂(g₊), v₂(g₋)) (Theorem 9′). For any number of terms, which character patterns occur is exactly the column space of the exponent matrix mod 2^e (Theorem 10), so family existence is finite linear algebra.
- **Open:** whether some single hyperplane is certified for every residue of ΣA; relaxing c ≡ 0 mod m (PR #20 Theorem 3′ does it only partly); values of order 8 and up in closed form; whether any of this is in the literature.
- **Next step:** the constructed-family line is now essentially complete (existence is decided by Theorem 10). Further progress on real open instances (the Hard preset, the order-10 Positivity case) needs an effective approximation or transcendence input that isn't available; don't spend more time widening families.
- **Run the checker:** see Reproduce.
