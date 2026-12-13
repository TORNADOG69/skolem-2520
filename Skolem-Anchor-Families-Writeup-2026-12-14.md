# Explicit zero-free families for order-6 recurrences with equal-norm Gaussian roots

*Draft write-up of PRs #20 and #23, 2026-12-14. Not submitted or published anywhere. Constructed families, not a named open problem, and not general Skolem.*

## 1. Setting and main result

We study integer sequences

  u(n) = a·n + 2Re(c₁z₁ⁿ) + 2Re(c₂z₂ⁿ),  a ∈ Z, c_j = A_j + B_j·i ∈ Z[i], z_j ∈ Z[i],

which satisfy a linear recurrence of order 6 (characteristic roots 1, 1, z₁, z̄₁, z₂, z̄₂). Call the root pair (z₁, z₂) *past-frontier* if N(z₁) = N(z₂) = N, the four roots z₁, z̄₁, z₂, z̄₂ are pairwise non-associate, and no Gaussian prime divides three or more of them. These are the pairs that PR #14 flagged as having four dominant roots at every place dividing N, the configuration that the known decision procedures do not cover unconditionally.

**Lemma 1 (structure).** For a past-frontier pair, N is odd, every prime p | N is ≡ 1 mod 4, and if p^v ‖ N with p = ππ̄, each z_j is divisible by exactly one of π, π̄, to the power v.

*Proof.* 1+i or an inert prime dividing N would divide all four roots. If π and π̄ both divided z₁, then π would divide z₁ and z̄₁, hence neither z₂ nor z̄₂, so p ∤ N(z₂). ∎

Call p | N *agreeing* if z₁, z₂ are divisible by the same one of π, π̄, and *disagreeing* otherwise; both kinds occur (otherwise z₂ ~ z₁ or z₂ ~ z̄₁). Let g₊, g₋ be the gcd of v_p(N) over agreeing and over disagreeing primes.

**Main Theorem.** Let (z₁, z₂) be past-frontier and e ≥ 1 + max(v₂(g₊), v₂(g₋)). There are infinitely many primes p ≡ 1 mod 2^(e+2) with the following property. Write p − 1 = 2^s·m with m odd and t = s − e + 1 (so t ≥ 3). Then for every a odd and prime to pm, every A ≡ 2^(t−3) mod 2^(t−2), and all B₁, B₂ ∈ Z,

  a·n + 2Re(m(A + B₁i)·z₁ⁿ) + 2Re(m(A + B₂i)·z₂ⁿ) ≠ 0 for every n ≥ 0.

The bound on e is sharp: for smaller e no prime p ≡ 1 mod 2^(e+2) has the property used in the proof. A second family, with A₁, A₂ free in one residue class of A₁ + A₂ and B₂ = ±B₁, exists from e ≥ 1 + min(v₂(g₊), v₂(g₋)) (Theorem 9′ below).

Each family is certified by one explicit prime; Kummer theory and Chebotarev are used only to show that such primes exist (and are infinite in number).

Examples (all checked by computer, proved by the theorems below):
- (−19+4i, −16+11i), N = 377: for A₁ + A₂ odd and any B, n + 2Re((A₁+Bi)(−19+4i)ⁿ) + 2Re((A₂−Bi)(−16+11i)ⁿ) ≠ 0 (p = 5, PR #20 Theorem 1).
- (−18+i, −17+6i), N = 325: for A odd and any B₁, B₂, n + 2Re((A+B₁i)(−18+i)ⁿ) + 2Re((A+B₂i)(−17+6i)ⁿ) ≠ 0 (p = 17, t = 3).
- (−144+17i, −143+24i), N = 145², a square norm: for A odd and any B₁, B₂, n + 2Re((A+B₁i)(−144+17i)ⁿ) + 2Re((A+B₂i)(−143+24i)ⁿ) ≠ 0 (p = 17, t = 3).

## 2. The level anchor

Fix a prime p ≡ 1 mod 4, p − 1 = D = 2^s·m with m odd, I = √−1 ∈ Z_p and φ: Z[i] → Z_p with i ↦ I. Let ω be the Teichmüller character. For a level 2 ≤ t ≤ s put e = s − t + 1, ψ(x) = x^((p−1)/2^e) on F_p^×, and Ψ(z) = Teichmüller lift of ψ(φ(z)) ∈ μ_(2^e). Allow any number of terms: u(n) = a·n + Σ_j 2Re(c_j z_jⁿ).

**Theorem 7.** Suppose (1) a is odd and prime to pm; (2) every N(z_j) is odd and prime to p; (3) every c_j ≡ 0 mod m; (4) ΣA_j ≡ 2^(t−2) mod 2^(t−1); (5) for every odd k < 2^e, S_k := Σ_j [Ψ(z_j)^k φ(c_j) + Ψ(z̄_j)^k φ(c̄_j)] = 0. Then u(n) ≠ 0 for all n ≥ 0.

*Proof.* Mod m, u(n) ≡ a·n, so m | n at a zero. Odd norm gives z² ≡ 1 mod 2, hence z^(2^v) ≡ 1 mod 2^v by squaring, so Re(c zⁿ) ≡ A mod 2^v when 2^v | n. Odd n gives u(n) odd; 2^v ‖ n with 1 ≤ v ≤ t−2 gives u(n) ≡ 2^v mod 2^(v+1) (as 2^(t−1) | 2ΣA); 2^(t−1) | n gives u(n) ≡ n + 2^(t−1) mod 2^t. So every zero has n ≡ r mod D with r = m·2^(t−1)·k, k odd, and then ω(φz)^r = Ψ(z)^k. For such n,

  u(n) = a·n + S_k + Σ_j [Ψ(z_j)^k φ(c_j)(⟨φz_j⟩ⁿ − 1) + Ψ(z̄_j)^k φ(c̄_j)(⟨φz̄_j⟩ⁿ − 1)],

and each ⟨x⟩ⁿ − 1 = exp(n log⟨x⟩) − 1 has valuation ≥ v_p(n) + 1. With S_k = 0, v_p(u(n)) = v_p(n) < ∞ for n ≥ 1, and u(0) = 2ΣA ≠ 0. ∎

Condition (5) is integer linear algebra in the A_j, B_j once the values Ψ(z_j), Ψ(z̄_j) are known. Two closed forms for a pair:
- *A-type pair:* Ψ(z̄_j) = Ψ(z_j) and Ψ(z₂) = −Ψ(z₁) give S_k = 2Ψ(z₁)^k·(Re c₁ − Re c₂): condition (5) is A₁ = A₂.
- *B-type pair:* Ψ(z̄_j) = −Ψ(z_j) and Ψ(z₂) = ±Ψ(z₁) give S_k = 2I·Ψ(z₁)^k·(Im c₁ ± Im c₂): condition (5) is B₂ = ∓B₁.
With c_j = m(A_j + B_j i), condition (4) for the A-type pair reads A ≡ 2^(t−3) mod 2^(t−2), so t ≥ 3.

PR #20's Theorems 1 and 3 are the B-type case at t = s; PR #23's Theorem 6 is the A-type case at t = s.

## 3. Which character values occur

**Theorem 10.** Let w₁, …, w_r ∈ Z[i] have odd norm and let V be their exponent matrix over the Gaussian primes dividing them (units dropped). For e ≥ 1, a vector (k₁, …, k_r) mod 2^e is the vector of discrete logs of ψ(w₁), …, ψ(w_r) (for some generator of μ_(2^e)(F_p)) at some prime p ≡ 1 mod 2^(e+2) with p ∤ ∏N(w_l) if and only if it lies in the column space of V mod 2^e; and then it does so at infinitely many such p.

*Proof.* (⇒) χ = ψ∘φ is a homomorphism on the group Γ generated by i and the primes dividing the w_l, and χ(i) = I^((p−1)/2^e) = 1 because 4 | (p−1)/2^e. So log χ(w_l) = Σ_π V_{lπ}·log χ(π). (⇐) Let F = Q(ζ_(2^(e+2))) ⊇ Q(i, μ_(2^e)). F/Q(i) is unramified away from 1+i, so an element of Γ that is a 2^e-th power in F has all its valuations divisible by 2^e; and i = ζ_(2^(e+2))^(2^e). Hence Γ ∩ F^(×2^e) = ⟨i⟩Γ^(2^e). Any choice of χ(π) ∈ μ_(2^e) therefore gives a character of Γ trivial on Γ ∩ F^(×2^e), which by Kummer theory is the action of some σ ∈ Gal(F(Γ^(1/2^e))/F). By Chebotarev, σ is the Frobenius of infinitely many degree-one primes 𝔓 of F; for p = N𝔓 (≡ 1 mod 2^(e+2)) and P = 𝔓 ∩ Z[i], ψ(φ_P(x)) = χ(x) on Γ. ∎

So whether Theorem 7 yields a family for a given root set at a given level is decided by finite linear algebra mod 2^e, with no prime search.

## 4. Every past-frontier pair

**Theorem 9.** For a past-frontier pair and e ≥ 1, an A-type pattern (ψ(z̄_j) = ψ(z_j), ψ(z₂) = −ψ(z₁)) occurs at some (equivalently, infinitely many) p ≡ 1 mod 2^(e+2) iff 2^e ∤ g₊ and 2^e ∤ g₋.

*Proof.* By Lemma 1, with x_π = log χ(π) and P, P′ (Q, Q′) the sums of v_p·x_π, v_p·x_π̄ over agreeing (disagreeing) primes, π the prime dividing z₁: log χ(z₁) = P + Q, log χ(z̄₁) = P′ + Q′, log χ(z₂) = P + Q′, log χ(z̄₂) = P′ + Q. The A-type conditions are equivalent to Σ₊ v_p(x_π − x_π̄) ≡ Σ₋ v_p(x_π − x_π̄) ≡ 2^(e−1) mod 2^e, solvable iff 2^e ∤ g₊, g₋. Apply Theorem 10. ∎

**Theorem 9′.** The B-type pattern (ψ(z̄_j) = −ψ(z_j), ψ(z₂) = ±ψ(z₁)) occurs iff 2^e ∤ g₊ or 2^e ∤ g₋. (Same computation, with 2^(e−1) on one side only.)

The Main Theorem follows from Theorems 7 and 9. Consequences:
- Non-square N: some v_p is odd, so g₊ or g₋ is odd and the B-type family exists at e = 1; this is PR #20 Theorem 3 (there via Dirichlet and reciprocity).
- e = 1 for the A-type family iff g₊, g₋ are both odd, equivalently z₁z₂ ∉ ⟨i, N⟩·Q(i)^(×2). Below norm 3000 that is 132 of the 148 past-frontier pairs.
- Square N: every v_p is even, so the quadratic level never works (which is why PR #20 could not reach square norms), but Theorem 9 gives a family at e = 1 + max(v₂(g₊), v₂(g₋)) ≥ 2. All 62 past-frontier pairs with odd square norm below 1500² have e = 2 or 3.

## 5. Relation to the literature (as far as checked)

- The anchor step is Skolem's p-adic method (Skolem 1934; Mahler, Lech): on a residue class mod p − 1, u is a p-adic analytic function, and S_k = 0 forces its only zero there to be n = 0. The pinning step is a congruence argument of the kind in the "Skolem conjecture" (exponential local-global principle, Bertók–Hajdu). Theorem 5 of PR #20 (ΣA = 0 at a Fermat prime) is likely folklore.
- Bilu, Luca, Nieuwveld, Ouaknine, Purser, Worrell, "Skolem Meets Schanuel" (arXiv 2204.13417) decide Skolem for such sequences assuming the p-adic Schanuel conjecture; the families here are unconditional and explicit, but cover only parameter sets of positive codimension.
- Bacik, Ouaknine, Purser, Worrell, "On the p-adic Skolem Problem" (STACS 2026) ask whether for every LRS some prime has only rational p-adic zeros. In each family above, at the certifying prime, the only p-adic zero in each allowed class mod p − 1 is n = 0, and the other classes are excluded by congruences mod p − 1: a certificate of exactly the multi-prime shape of their Theorem 20.
- We did not find Theorems 7, 9 or 10 in the sources checked (the Skolem survey, Skolem Meets Schanuel, the LICS 2022 and STACS 2026 papers, the prime-powers paper 2006.07432, MFCS 2025). That is not a novelty claim; an expert should check.

## 6. Labels

- **Proved:** Lemma 1, Theorems 7, 9, 9′, 10, the Main Theorem, the three examples. Theorem 10 uses standard Kummer theory and Chebotarev.
- **Checked:** everything in PR #23's checker (sections 1–10, about 1 min): pinning exhaustively for t ≤ 5, the Teichmüller identity, 192 + 116 random family members (anchor sums mod p¹², pinning, small n, valuations), the e* and e_B* formulas on 210 listed and 60 random pairs (prime found at the formula's level, none one level lower), and Theorem 10 on 16 random three-root sets (exact match of the realized and predicted pattern sets).
- **Guess / open:** novelty (section 5); a single hyperplane certified for every residue of A₁ + A₂; anything about real open instances, which need an effective approximation or transcendence input not available here.

## Reproduce

    python3 -I check_skolem_level_anchors.py    # PR #23's checker, on this branch; about 1 min, standard library only

## Handoff for Codex Astra 2

- **Proved:** see Labels. This file is a self-contained write-up of PRs #20 and #23, with the Main Theorem covering every past-frontier pair.
- **Open:** a literature check by someone who knows the Skolem-conjecture literature (Bertók–Hajdu, Schinzel) and the p-adic Skolem papers; whether the write-up is worth a short note.
- **Next step:** read sections 2–4 for errors, especially the proof of Theorem 10 (Γ ∩ F^(×2^e) = ⟨i⟩Γ^(2^e)) and the sign bookkeeping in Theorem 9.
- **Run the checker:** see Reproduce.
