# Explicit zero-free families for order-6 recurrences with equal-norm Gaussian roots

*Draft write-up of PRs #14 and #16 to #23, 2026-12-14. Not submitted or published anywhere. Constructed families, not a named open problem, and not general Skolem.*

## 1. Setting and main result

We study integer sequences

  u(n) = a·n + 2Re(c₁z₁ⁿ) + 2Re(c₂z₂ⁿ),  a ∈ Z, c_j = A_j + B_j·i ∈ Z[i], z_j ∈ Z[i],

which satisfy a linear recurrence of order 6 (characteristic roots 1, 1, z₁, z̄₁, z₂, z̄₂). Call the root pair (z₁, z₂) *past-frontier* if N(z₁) = N(z₂) = N, the four roots z₁, z̄₁, z₂, z̄₂ are pairwise non-associate, and no Gaussian prime divides three or more of them. These are the pairs that PR #14 flagged as past the known decidability frontier. Precisely: the Mignotte–Shorey–Tijdeman–Vereshchagin theorem (as presented by Bilu et al., arXiv 2501.16290, Theorem 1.4) decides Skolem for a non-degenerate LRS with at most 2 dominant roots at some place, finite or infinite, or exactly 3 at an infinite place; Bacik's refinement (Theorem 1.6 there) covers at most 4 distinct roots. Our sequences have 5 distinct roots (1, z₁, z̄₁, z₂, z̄₂). By Lemma 1 below, at each place above a prime p | N exactly two of the four z's are units, so with the root 1 there are 3 dominant roots there; at every other finite place there are 5; at the infinite place there are 4. So neither theorem applies. (A Gaussian prime dividing three of the four roots would leave 2 dominant roots at its place, which is why that case is excluded.)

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

## 2. The anchor principle (PRs #14, #17, #18)

Everything below rests on one p-adic step. Let u(n) = a·n + Σ_j 2Re(c_j z_jⁿ) with a ∈ Z and c_j, z_j ∈ Z[i], and let p be an odd prime with p ∤ a·N(c_j)·N(z_j) for all j. Put O = Z_p and D = p − 1 if p ≡ 1 mod 4 (split), and O = Z_p[i] and D = p² − 1 if p ≡ 3 mod 4 (inert). Fix φ: Z[i] → O and let ω be the Teichmüller lift, so every unit x of O is ω(x)·⟨x⟩ with ω(x)^D = 1 and ⟨x⟩ ∈ 1 + pO.

**Theorem A (joint anchor, PR #18).** If, for a residue r mod D,

  S(r) := Σ_j [φ(c_j)·ω(φz_j)^r + φ(c̄_j)·ω(φz̄_j)^r] = 0 exactly in O,

then v_p(u(n)) = v_p(n) for every n ≥ 1 with n ≡ r mod D. So u has no zero n ≥ 1 in that class.

*Proof.* For n ≡ r mod D, φ(u(n)) = a·n + S(r) + Σ (unit)·(⟨x⟩ⁿ − 1) over the 2·(number of terms) roots x. Each ⟨x⟩ⁿ − 1 = exp(n·log⟨x⟩) − 1 has valuation ≥ v_p(n) + 1 (p odd, O unramified). Since p ∤ a, v_p(u(n)) = v_p(n). ∎

S(r) = 0 is decided exactly: after dividing by one term, every root of unity involved has order dividing some m with p ∤ m, so S(r) = 0 iff an explicit integer polynomial is divisible by the cyclotomic polynomial Φ_m.

Special cases, in the order they were found:
- *Inert anchor (PR #14):* p ≡ 3 mod 4 and each term vanishes on its own mod p (p | Re(c_j z_j^r)). When c̄_j/c_j ∈ {±1, ±i} this forces exact cancellation, and since z^(p+1) ≡ N(z) mod p the class can be taken mod p + 1. If every c_j is an integer and every N(z_j) is a quadratic non-residue mod p, the class r = (p+1)/2 works. This is the mechanism of the Eq 13 proof on main (p = 23, n ≡ 12 mod 24). The condition on c̄/c is needed: it fails for the Hard preset's c = 4 + i.
- *Split anchor (PR #17):* the same at p ≡ 1 mod 4, period p − 1.
- *Joint anchor (PR #18):* the terms cancel only together. Example: n + 2Re((−8+i)ⁿ) + 2Re((1+i)(−7+4i)ⁿ) at p = 7, r = 28 mod 48, where S = 2ζ + 2ζ⁴ = 2ζ(1 + ζ³) = 0 with ζ a primitive 6th root of unity.
- *Level anchor (Theorem 7 below):* S(r) = 0 imposed only on the classes that a 2-adic congruence leaves open, which turns the condition into linear algebra on character values.

## 3. Certificates for single sequences (PRs #14, #16, #17, #18)

Fix a sequence u. A **certificate** that u has no zero is:
1. an exact check that u(n) ≠ 0 for n < 64;
2. the residue ẑ mod D that any zero n ≥ 64 must lie in, where ẑ is the profinite zero built prime by prime (at an odd prime q the next q-adic digit is forced by u(n) − u(n′) ≡ n − n′, the digit lemma of PRs #6 and #12; at 2 the residues are lifted bit by bit, with one branch in every case here);
3. a prime p with S(ẑ mod D) = 0, so Theorem A excludes the class.

Equivalently, the p-adic component of the profinite zero is visibly 0, while u(0) ≠ 0, so the profinite zero is not a natural number. The checkers confirm ẑ ≡ 0 mod p³ (mod p⁴ for joint anchors) at every certifying prime, independently.

On PR #14's test list (4,851 sequences n + 2Re(c₁z₁ⁿ) + 2Re(c₂z₂ⁿ) over 11 past-frontier root pairs with norms 65 to 377 and small coefficients; 366 have a zero below 64, so 4,485 are candidates):

| certificate type | primes below | certified zero-free | still open |
|---|---|---|---|
| inert, per term (PR #14, brute force) | 120 | 1,202 | 3,283 |
| inert, per term, via ẑ (PR #16) | 100,000 | 1,666 | 2,819 |
| inert and split, per term (PR #17) | 100,000 | 1,918 | 2,567 |
| plus joint (PR #18) | 10,000 (joint), 100,000 (per term) | 2,278 | 2,207 |

The open fraction falls only slowly with the prime bound, about like (log P)^(−0.17). No open case is shown to be uncertifiable. The Hard preset of the SKOLEM tool has no joint anchor below 3,000, consistent with PR #10's obstruction (its anchors are irrational, so no finite certificate of this shape exists there).

## 4. Families at a fixed prime (PR #19)

For a fixed root pair and a fixed small prime (p = 7 with D = 48, or p = 17 with D = 16), u(n) mod D depends only on x = (A₁, B₁, A₂, B₂) mod D/2, and an exhaustive check shows each residue of x has exactly one zero class r(x) mod D. For each r, S(r) = 0 is linear in x, with an exact solution lattice L_r ⊂ Z⁴. Every x ∈ L_{r(x)} gives a zero-free sequence (n ≥ 1, and n = 0 unless r(x) = 0 and A₁ + A₂ = 0). This gives 24 rank-3 hyperplane families at p = 7, 17 and 14 more at the split primes 13, 29, 37 (all at r = D/2, explained by quadratic characters). Every one of PR #14's 11 root pairs carries at least one. Example: for all A₁ + A₂ ≡ 22 mod 24 and any B,

  n + 2Re((A₁+Bi)(−12+i)ⁿ) + 2Re((A₂+Bi)(−9+8i)ⁿ) ≠ 0 for all n ≥ 0.

PR #19's families depend on the prime, and the pinning step is a finite search. PRs #20 and #23 replace both with proofs: the pinning becomes a 2-adic argument valid at every level, and the existence of a suitable prime becomes Theorem 10. That is the content of sections 5 to 7.

## 5. The level anchor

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

## 6. Which character values occur

**Theorem 10.** Let w₁, …, w_r ∈ Z[i] have odd norm and let V be their exponent matrix over the Gaussian primes dividing them (units dropped). For e ≥ 1, a vector (k₁, …, k_r) mod 2^e is the vector of discrete logs of ψ(w₁), …, ψ(w_r) (for some generator of μ_(2^e)(F_p)) at some prime p ≡ 1 mod 2^(e+2) with p ∤ ∏N(w_l) if and only if it lies in the column space of V mod 2^e; and then it does so at infinitely many such p.

*Proof.* (⇒) χ = ψ∘φ is a homomorphism on the group Γ generated by i and the primes dividing the w_l, and χ(i) = I^((p−1)/2^e) = 1 because 4 | (p−1)/2^e. So log χ(w_l) = Σ_π V_{lπ}·log χ(π). (⇐) Let F = Q(ζ_(2^(e+2))) ⊇ Q(i, μ_(2^e)). F/Q(i) is unramified away from 1+i, so an element of Γ that is a 2^e-th power in F has all its valuations divisible by 2^e; and i = ζ_(2^(e+2))^(2^e). Hence Γ ∩ F^(×2^e) = ⟨i⟩Γ^(2^e). Any choice of χ(π) ∈ μ_(2^e) therefore gives a character of Γ trivial on Γ ∩ F^(×2^e), which by Kummer theory is the action of some σ ∈ Gal(F(Γ^(1/2^e))/F). By Chebotarev, σ is the Frobenius of infinitely many degree-one primes 𝔓 of F; for p = N𝔓 (≡ 1 mod 2^(e+2)) and P = 𝔓 ∩ Z[i], ψ(φ_P(x)) = χ(x) on Γ. ∎

So whether Theorem 7 yields a family for a given root set at a given level is decided by finite linear algebra mod 2^e, with no prime search.

## 7. Every past-frontier pair

**Theorem 9.** For a past-frontier pair and e ≥ 1, an A-type pattern (ψ(z̄_j) = ψ(z_j), ψ(z₂) = −ψ(z₁)) occurs at some (equivalently, infinitely many) p ≡ 1 mod 2^(e+2) iff 2^e ∤ g₊ and 2^e ∤ g₋.

*Proof.* By Lemma 1, with x_π = log χ(π) and P, P′ (Q, Q′) the sums of v_p·x_π, v_p·x_π̄ over agreeing (disagreeing) primes, π the prime dividing z₁: log χ(z₁) = P + Q, log χ(z̄₁) = P′ + Q′, log χ(z₂) = P + Q′, log χ(z̄₂) = P′ + Q. The A-type conditions are equivalent to Σ₊ v_p(x_π − x_π̄) ≡ Σ₋ v_p(x_π − x_π̄) ≡ 2^(e−1) mod 2^e, solvable iff 2^e ∤ g₊, g₋. Apply Theorem 10. ∎

**Theorem 9′.** The B-type pattern (ψ(z̄_j) = −ψ(z_j), ψ(z₂) = ±ψ(z₁)) occurs iff 2^e ∤ g₊ or 2^e ∤ g₋. (Same computation, with 2^(e−1) on one side only.)

The Main Theorem follows from Theorems 7 and 9. Consequences:
- Non-square N: some v_p is odd, so g₊ or g₋ is odd and the B-type family exists at e = 1; this is PR #20 Theorem 3 (there via Dirichlet and reciprocity).
- e = 1 for the A-type family iff g₊, g₋ are both odd, equivalently z₁z₂ ∉ ⟨i, N⟩·Q(i)^(×2). Below norm 3000 that is 132 of the 148 past-frontier pairs.
- Square N: every v_p is even, so the quadratic level never works (which is why PR #20 could not reach square norms), but Theorem 9 gives a family at e = 1 + max(v₂(g₊), v₂(g₋)) ≥ 2. All 62 past-frontier pairs with odd square norm below 1500² have e = 2 or 3.

## 8. Relation to the literature (as far as checked)

- The anchor step is Skolem's p-adic method (Skolem 1934; Mahler, Lech): on a residue class mod p − 1, u is a p-adic analytic function, and S_k = 0 forces its only zero there to be n = 0. The pinning step is a congruence argument of the kind in the "Skolem conjecture" (exponential local-global principle, Bertók–Hajdu). Theorem 5 of PR #20 (ΣA = 0 at a Fermat prime) is likely folklore.
- Bilu, Luca, Nieuwveld, Ouaknine, Purser, Worrell, "Skolem Meets Schanuel" (arXiv 2204.13417) give an algorithm for the Skolem Problem for *simple* LRS, whose termination assumes the Skolem conjecture (exponential local-global principle) and the p-adic Schanuel conjecture. As we understand it, its certificates combine the same two ingredients used here: a congruence that pins the possible zeros to finitely many classes, and a p-adic argument on each class. Two differences: (1) the sequences here are not simple (the root 1 is double because of the a·n term), so that algorithm does not apply to them as stated; (2) the certificates here are unconditional, and for the families in sections 4 to 7 they come with an explicit or proved-to-exist prime rather than a search whose termination is conjectural. In the other direction, our families are thin (positive codimension in coefficient space), while their algorithm targets every simple LRS.
- Bilu et al., "Skolem Problem for Linear Recurrence Sequences with 4 Dominant Roots" (arXiv 2501.16290, 2025) is an exposition of the unconditional decidability results (Mignotte–Shorey–Tijdeman, Vereshchagin, Bacik). It contains no family results of our kind, and as explained in section 1 our sequences lie outside its hypotheses.
- Bacik, Ouaknine, Purser, Worrell, "On the p-adic Skolem Problem" (STACS 2026) ask whether for every LRS some prime has only rational p-adic zeros. In each family above, at the certifying prime, the only p-adic zero in each allowed class mod p − 1 is n = 0, and the other classes are excluded by congruences mod p − 1: a certificate of exactly the multi-prime shape of their Theorem 20.
- We did not find Theorems 7 or 9, or anything like the families here, in the sources checked (the Skolem survey, Skolem Meets Schanuel, Bilu et al. 2025, the LICS 2022 and STACS 2026 papers, the prime-powers paper 2006.07432, MFCS 2025). That is not a novelty claim; an expert should check.

## 9. What is new and what is known

**Prior work on Eq 13 (added Dec 23).** The Eq 13 proof on main was not the first.
- Andrii Kalchuk posted an elementary zero-freeness certificate for an order-six instance on Zenodo on Nov 5, 2026 (DOI 10.5281/zenodo.23964822). It uses congruences mod 3, 4, 16 and 23 plus a binomial lifting lemma. The record doesn't print the formula, but it describes the open order-6 case from the survey and from Nieuwveld's thesis, so it is almost certainly Eq 13.
- Kalchuk followed with a Lean formalization and a "coefficient-family extension" on Nov 28 (DOI 10.5281/zenodo.24614180). Its files can't be read from here, so any overlap with our constructed families (#6, #14, #19–#23) is unchecked.
- Daniele Scaratti posted a proof with Lean sources on Nov 24, 2026 (DOI 10.5281/zenodo.24507476): an odd multiple of 12, then 23-adic.
- The Dec 11 note on main (DOI 10.5281/zenodo.25076696, aiXiv 2612.03712) uses the same mechanism and came after both.


Known (standard or in the literature):
- Skolem's p-adic method and the fact that a p-adic analytic function on a residue class has finitely many zeros; the Teichmüller splitting and the valuation bound in Theorem A's proof.
- Excluding residue classes by congruences, and the idea of a multi-prime certificate (Skolem conjecture; Skolem Meets Schanuel; Bacik et al.).
- Kummer theory and Chebotarev density, used in Theorem 10 as black boxes.
- The specific instances from the LICS 2022 paper (PR #21) are settled in Skolem Meets Schanuel, Examples 16 and 17.

Possibly new (not found in the sources in section 8; an expert should confirm):
- Theorem 7 (level anchor): combining a 2-adic pinning at level t with an anchor condition imposed only on the odd multiples of m·2^(t−1), so that the anchor condition becomes a statement about 2^e-th power characters.
- Theorem 10 is a routine application of Kummer theory and Chebotarev (independence of power-residue characters), likely known in some form; what may be new is only its use here to decide which families exist.
- Theorem 9 and the Main Theorem: every past-frontier equal-norm pair, square norms included, carries an explicit infinite zero-free family, at a level that is computed exactly and is sharp.
- The finite-list counts (2,278 of 4,851) and the PR #19 lattices are computations, not theorems of independent interest.

Not new and not claimed: any decision procedure, any result on the Hard preset or on a named open instance (the SKOLEM tool's Hard order-6 preset, the survey's §8.4 order-10 Positivity example). Both need an effective approximation or transcendence input that nobody has.

## 10. Labels

- **Proved:**
  - Theorem A and its special cases (sections 2), with the exact cyclotomic test for S(r) = 0.
  - The 2,278 certificates of section 3 (given Theorem A, the digit lemma of PRs #6 and #12 behind ẑ, and the exact check of n < 64).
  - PR #19's family theorem and its 38 rank-3 families (section 4), including the quadratic-character explanation of the 14 at r = D/2.
  - Lemma 1, Theorems 7, 9, 9′, 10, the Main Theorem and the three examples (sections 1, 5 to 7). Theorem 10 uses standard Kummer theory and Chebotarev.
- **Re-derived by hand (Dec 14):** Lemma 1, the 2-adic pinning in Theorem 7, the A- and B-type closed forms, both directions of Theorem 10 (including χ(i) = 1 and Γ ∩ F^(×2^e) = ⟨i⟩Γ^(2^e)), the bookkeeping in Theorems 9 and 9′, and the criterion e* = 1 ⟺ z₁z₂ ∉ ⟨i, N⟩Q(i)^(×2). No error found.
- **Computer-checked:**
  - An extra edge test outside the checkers: the pair (−18+i, −17+6i) at e = 2 at twelve primes (17 to 3793, including p with m = 21, 27, 81 and with s = 6, so t up to 5), negative a, |B| up to 10⁶: no zero for n < 250, and 1,440 valuation tests on the allowed classes.
  - Each source PR's own checks, now all on this branch (see Reproduce): brute force over full periods agrees with the ẑ recursion; ẑ ≡ 0 mod p³ or p⁴ at every certifying prime; no zero n ≤ 200; thousands of random valuation tests; exhaustive pinning; the e* and e_B* formulas on 210 listed and 60 random pairs (prime found at the formula's level, none one level lower); Theorem 10 on 16 random three-root sets.
- **Guess / open:**
  - Novelty (sections 8 and 9), including overlap with Kalchuk's Nov 28 coefficient-family extension, which hasn't been read.
  - Whether the 2,207 open cases of section 3 are all certifiable at some prime (heuristically yes, slowly; none shown uncertifiable).
  - A single hyperplane certified for every residue of A₁ + A₂.
  - Anything about real open instances.

## 12. Break pass 2, nearest known results, a checkable case, and extensions (Dec 23)

**Break pass 2 (fresh reproof of the Main Theorem from its statement).** I rederived Theorem 7 and Theorems 9/10 without the old text and checked every step.

- Zeros have m | n, because u ≡ a·n mod m.
- Odd n gives u odd.
- 2^v ‖ n with 1 ≤ v ≤ t−2 gives u ≡ 2^v mod 2^{v+1}.
- 2^t | n gives u ≡ 2^{t−1} mod 2^t. So a zero has 2^{t−1} ‖ n, hence n ≡ m·2^{t−1}·k mod p−1 with k odd, and ω^r = Ψ^k.
- On that class φ(u(n)) = a·n + S_k + E with v_p(E) ≥ v_p(n) + 1 (binomial theorem).

Edge cases:
- **p | N(c):** allowed. The proof never needs φ(c) to be a unit.
- **p | N(z):** excluded by hypothesis (2). Theorem 10 supplies p ∤ N.
- **p | a:** excluded, since it's needed for v_p(a·n) = v_p(n).
- **n = 0:** u(0) = 2ΣA_j ≠ 0 by condition (4).
- **Exact versus mod p:** exactness is essential. If S_k ≡ 0 mod p but S_k ≠ 0, the branch function n ↦ a·n + S_k + E has derivative a ≢ 0 mod p, so it has a p-adic zero near −S_k/a. That zero isn't at 0, and the certificate fails. The A-type and B-type closed forms vanish identically, which is exact.
- **Sharpness of e:** Theorem 9 is an "iff", so the A-type pattern is impossible at every level e ≤ max(v₂(g₊), v₂(g₋)). "Sharp" means sharp for this mechanism only. A B-type family (Theorem 9′) can exist at a lower level.

No error found.

**Nearest known results (honest placement).**
- Theorem A (the anchor step v_p(u(n)) = v_p(n)) is the p-adic interpolation step of Skolem's method (Skolem 1934; Mahler–Lech). It is also the certificate shape of Bilu et al., *Skolem Meets Schanuel* (2022), there for simple sequences. It is not new.
- Theorems 9 and 10 use only standard Kummer theory and Chebotarev.
- The Eq 13 instance was proved first by Andrii Kalchuk (Zenodo, Nov 5 2026) and Daniele Scaratti (Zenodo, Nov 24 2026), with the same 23-adic anchor. Kalchuk's Nov 28 record adds "a coefficient-family extension". Its files couldn't be opened from here, so whether it already contains families like those of §§4–7 is **unknown**.
- What may be new: the explicit infinite families for **every** past-frontier pair, at the computed and sharp level e. If Kalchuk's family turns out to contain them, the Main Theorem is a corollary-level packaging of known pieces and should be described that way.

**A machine-checkable smallest case (PR #20 Theorem 1, N = 377).** Claim: for z₁ = −19+4i, z₂ = −16+11i, A₁ + A₂ odd and any B, n + 2Re((A₁+Bi)z₁ⁿ) + 2Re((A₂−Bi)z₂ⁿ) ≠ 0 for all n ≥ 0. The proof is three finite checks and one lemma:

1. u(0) = 2(A₁+A₂) ≠ 0.
2. (finite) Since z⁴ ≡ 1 mod 4, u mod 4 depends only on n and the coefficients mod 4. An exhaustive check shows every n with 4 | u(n) has n ≡ 2 mod 4.
3. (finite) Embed i ↦ I ∈ Z₅ with I ≡ 2. For n ≡ 2 mod 4, the Teichmüller part of xⁿ is ω(x)² = (x/5). The four Legendre signs of z₁, z̄₁, z₂, z̄₂ are (1, −1, 1, −1), so S = Σ ε_k φ(c_k) vanishes identically in A₁, A₂, B (exactly, in Z[I]).
4. (lemma) v₅((1+5y)ⁿ − 1) ≥ v₅(n) + 1, by the binomial theorem. So v₅(u(n)) = v₅(n) < ∞ for n ≥ 1.

No Lean toolchain is available here, and none was installed. `check_skolem_n377_mod5_family.py` is new code that shares nothing with the other checkers. It checks steps 1–4 exhaustively or exactly, adds a valuation spot check on 3,000 random members, an exact search to n < 400, and a negative control (A₁ + A₂ even breaks step 2).

**Extensions.**
- **More pairs, order 8 and up (proved).** Theorem 7 already allows any number of terms and needs no equal norms. Theorem 10 applies to any finite set of odd-norm Gaussian integers. So for k pairs, a family exists at level e as soon as the A-type conditions for all pairs are simultaneously solvable mod 2^e in the column space of the joint exponent matrix. Each pair then gets A_{2j−1} = A_{2j}, and condition (4) applies to the total ΣA. This is mechanical: the same proof, nothing new.
- **Polynomial term of degree > 1 (proved, with an obstruction).** Let P(n) = a·n + n²Q(n) with Q ∈ Z[n] and a odd, prime to pm.
  - The 2-adic step is unchanged, because n²Q(n) has 2-adic valuation ≥ 2v ≥ v+1.
  - The p-adic step goes through exactly when P(n) ≢ 0 mod p for every n ≢ 0 mod p in the zero class. For example, it goes through when P ≡ a·n mod p, that is, when every coefficient of Q is divisible by p.
  - Otherwise, say P = a·n + b·n² with p ∤ b. Then n ≡ −a/b mod p is a simple root of P mod p, since P′ ≡ −a there. Hensel gives a genuine p-adic zero of the branch function in that class, so this prime certifies nothing there.
  - With no linear term (P = b·n²), the step fails outright: v_p(P(n)) = 2v_p(n), while the error is only ≥ v_p(n)+1.
  - So degree > 1 needs either the coefficients of Q divisible by the anchor prime, or a second prime or argument for the extra p-adic zeros. That is standard Skolem-method behaviour, not a new obstruction.

## 13. Past the degree > 1 block: quadratic terms bring congruences back (Dec 23)

Section 12 left one opening. With a polynomial part of degree 2 or more, the anchor step fails unless the extra coefficients vanish mod the anchor prime, because Hensel then produces a second p-adic zero. This section shows the block is real for the anchor method but does not matter: a degree-2 term breaks the equidistribution of Theorem G (PR #35), so plain congruences take over.

Setting. u(n) = P(n) + 2Re(c1 z1^n) + 2Re(c2 z2^n) with the N = 377 pair z1 = -19+4i, z2 = -16+11i of section 12 and c1, c2 in Z[i]. For deg P = 2 this is an integer LRS of order 7 with characteristic polynomial (x-1)^3 (x^2+38x+377)(x^2+32x+377), so not simple, with four dominant roots at infinity.

**Fact 13.1 (proved, elementary).** u has a congruence certificate (a modulus M with M not dividing u(n) for every n) if and only if u has no zero in the profinite integers, that is, no compatible choice of n mod every M with M | u(n). Proof: u mod M is periodic, so the sets of zero classes mod M form an inverse system of finite sets; it has an inverse limit point iff every set is nonempty (compactness).

**Fact 13.2 (proved).** At a split prime q not dividing 2·377 and an exponential branch r mod T_q, the condition "some n = r mod T_q has q | u(n)" is "the value -E(r) lies in P(Z/q)", where E(r) is the exponential part. For P = d + a n with q not dividing a, P(Z/q) is everything, so every branch survives at every such prime. That is the mechanism behind Theorem G. For P = d + a n + b n^2 with q not dividing b, P(Z/q) has (q+1)/2 elements, so each split prime removes roughly half the branches.

**Heuristic (a guess, not proved).** The periods T_q = q - 1 of primes q with smooth q - 1 share factors, so their lcm L grows slowly while each prime halves the survivors. The expected number of survivors mod L is about L·2^(-k) after k such primes, which tends to 0. So a zero-free sequence with deg P >= 2 should generically have no profinite zero and hence a certificate.

**Computer-checked (check_skolem_degree2_certificates.py).**
- u(n) = n^2 + n + 2Re(z1^n) + 2Re(z2^n) (terms 4, -68, 966, -8458, ...) has no zero. Certificate: moduli 9, 32, 125, 37, 97, 181, 449, 577, period L = 504,000.
- u(n) = 2n^2 + n + 2Re(z1^n) has no zero (moduli 9, 32, 125 and nine split primes up to 1009). Here the anchor block is visible: u has two genuine 5-adic zero classes (stable from 5^2 to 5^5), and the other primes kill both.
- u(n) = n^3 + n + 2Re(z1^n) + 2Re(z2^n) has no zero (moduli 32, 125).
- Random sample (seed 20261223, coefficients up to 50): every one of the 398 quadratic and cubic sequences with no zero in 0..60 has a certificate, found with split primes below 1500. The 4 sequences with a real zero (all at n = 0) and 200 sequences with a zero planted at some n0 in 1..6 are never certified. Of the linear sequences, 142 have certificates, and every one of them uses a modulus sharing a prime with a, exactly as Theorem G predicts.
- Each certificate is a finite proof, and it covers every parameter tuple (P, c1, c2) congruent to the given one mod the certificate's moduli. So each case gives an infinite family of zero-free order-7 sequences.

**Theorem 13.3 (proved, one line of 2-adic algebra).** Let z1 = 1 + 4γ1 and z2 = 1 + 4γ2 in Z[i], let c1, c2 be in Z[i], and put s = Re c1 + Re c2 and t = Re(c1γ1 + c2γ2). If s mod 16 is not 0, 8 or 14 + 8t, then u(n) = n² + 2Re(c1 z1^n) + 2Re(c2 z2^n) is never 0 mod 32, so it has no zero.

*Proof.* For n odd, u(n) is odd. For n = 2m, the binomial theorem gives z^(2m) ≡ 1 + 8mγ mod 16, so u(2m) ≡ 4m² + 2s + 16mt mod 32. This vanishes mod 32 iff 2m² + s + 8mt ≡ 0 mod 16, that is s ≡ 14 + 8t (m odd) or s ≡ 0, 8 (m even). ∎

The condition is exact: on 6,000 random tuples, every "safe" tuple has no zero mod 32 and every other tuple has one. The theorem covers infinitely many root pairs of every norm that has two essentially different representations of this shape, for example z1 = 1 + 8i, z2 = −7 + 4i (norm 65) with c1 = c2 = 1. With n in place of n², Theorem G shows that no modulus prime to the coefficient of n works for any pair.

**Why no closed form for n² + n (proved, one line).** x² + x = c is solvable in Z_2 for every even c (the discriminant 1 + 4c is a square in Z_2 iff c is even), so n² + n hits every even 2-adic residue, just as a linear term does. So 2 gives no certificate for n² + n (none of 2,000 random tuples with z ≡ 1 mod 4 has one up to 2^8), and its certificates come only from the roughly-halving branch test at odd split primes. That is why the sweep below is computer-checked case by case, with no closed-form criterion like Theorem 13.3.

**Sweep over root pairs (computer-checked, check_skolem_degree2_sweep.py).** For all 3,360 equal-norm pairs (z1, z2) of primitive Gaussian integers below norm 3000 (orientations counted separately, conjugate and associate pairs removed), u(n) = n² + n + 2Re(z1^n) + 2Re(z2^n) was tested. 3,340 have a congruence certificate (at most 32 moduli, split primes below 2000). The other 20 have a real zero at a small n. So every zero-free sequence in the sweep is settled. Each certificate was re-verified from the integer recurrence, and the certificates are stored in degree2_sweep_n2_plus_n_norm3000.jsonl. Compare the linear analogue n + 2Re(z1^n) + 2Re(z2^n): by Theorem G no congruence settles any of them.

The checker re-verifies every certificate without Gaussian arithmetic: it rebuilds u mod m from the integer recurrence (checked against the definition for 40 terms), finds the exact period, lists the zero set over a full period and runs the CRT intersection again.

**Independent attack (Dec 23).** A fresh session wrote its own checkers from scratch (folder independent-break-20261223/) and tried to break Theorem 13.3 and the sweep. Theorem 13.3: the proof was rechecked by hand, and both directions held on 5,200 tuples mod 32 and mod 64 (coefficients up to 10^12, edge cases included), with no exact zero below n = 200 on the safe ones. Sweep: all 3,340 certificates re-verified by cycle detection plus CRT, and all 20 null rows have a real zero (each at n = 1). The verifier was itself tested on 150 certificates with one modulus removed: it rejected 94, and for 65 of those it found a real common zero. Nothing broke.

**Theorem 13.4 (one prime, proved).** Let q be an odd prime not dividing N(z1)N(z2). If 1 − 4E(r) is a non-square mod q for every exponential branch r mod T_q, where E(r) = 2Re(z1^r) + 2Re(z2^r) mod q, then n² + n + 2Re(z1^n) + 2Re(z2^n) has no zero. Proof: n² + n + E ≡ 0 mod q needs a root of x² + x + E in F_q, so its discriminant 1 − 4E must be a square. This works for split and inert q alike, because n mod q and n mod T_q are independent. The family is infinite across norms: for example, whenever z1 ≡ z2 ≡ 1 mod q and −15 is a non-square mod q. Computer-checked: one prime below 400 settles only 23 of the 3,340 sweep sequences by itself (q = 7, 11, 37, 157). The others need between 2 and 32 moduli at once (the median is 3). So there is no one-prime theorem behind the sweep. Its certificates really are combinations, which is what the halving heuristic predicts.

**Step 2, answered as far as it goes.** For n² + n, the prime 2 gives nothing (see above), and a single prime tied to the pair settles 23 of 3,340. "Every zero-free pair has a certificate" is, by Fact 13.1, the statement that no such sequence has a zero in the profinite integers. We could not prove it in general, and we found no counterexample: all 3,340 zero-free pairs below norm 3000 have certificates. It stays a heuristic (open).

**Step 2, continued: zeros at n = −1 (Dec 23 evening; check_skolem_degree2_negative_index.py).** By Fact 13.1, the only thing that can block a certificate is a zero of u's continuous extension to the profinite integers. The natural place for one is a negative index.

- **Proposition 13.7 (proved): degree 2 does not force a certificate for one-sided sequences.** Take z1 = 2 + i, z2 = 3(2 + i), c1 = i·z1, c2 = −i·z2, so u(n) = n² + n − 2(1 − 3^(n+1))·Im((2+i)^(n+1)).
  - *No zero for n ≥ 0.* Im((2+i)^m) ≠ 0 for m ≥ 1, since 2 + i and 2 − i are non-associate primes. So |u(n)| ≥ 2(3^(n+1) − 1) − n² − n > 0.
  - *A zero mod every m.* At every prime power the extension vanishes at n = −1:
    - for p ≠ 3, 5, by the two-sided value u(−1) = 0;
    - at p = 3, the z2 term dies 3-adically and what is left is 0 at −1;
    - at p = 5, (2+i)^n dies (2+i)-adically, and the surviving conjugate parts cancel because c2/z2 = −c1/z1.
  - So n ≡ −1 modulo a large period gives p^k | u(n) for every p^k at once, and no congruence certificate exists. The checker finds a zero mod every m ≤ 3000.
  - This is the degree-2 analogue of the survey's (2n+1)2^n. It is the reason the Skolem Conjecture is stated for two-sided sequences. Expected, not new.
- **Proposition 13.8 (proved): this mechanism never fires for the sweep's kind of pair.** Take c_j = ±i·z_j, so that the two-sided value at −1 vanishes. At each split prime 𝔭 dividing the norm, the dying terms cancel only if z1 and z2 have the same orientation at 𝔭 (with c2/z2 = −c1/z1) or opposite orientations (with c2/z2 = c1/z1). One sign choice has to work at every prime, so z1 and z2 have the same orientation everywhere (then associates) or the opposite orientation everywhere (then conjugate-associates). Both are excluded.
  - Example (checker): z1 = −19+4i, z2 = −16+11i (N = 377), c_j = i·z_j has u(−1) = 0 two-sided, so no modulus prime to 377 certifies it. Yet moduli 29², 13², 7², 2⁵, 5², 3², 29, 13, 109, 37, 349, 113, 53 certify that u(n) ≠ 0 for n ≥ 0. The 29-adic moduli see this, because the 29-adic extension of u is not 0 at −1: the part of z1^n divisible by a prime above 29 dies, and no cancellation replaces it.
- **Conjecture 13.9 (open).** Every zero-free n² + n + 2Re(z1^n) + 2Re(z2^n) with z1, z2 of equal norm and not associate or conjugate-associate has a congruence certificate.
  - Evidence: all 3,340 zero-free pairs below norm 3000.
  - Proposition 13.8 rules out the n = −1 mechanism.
  - We have no proof. A proof would need to exclude every profinite zero, which is a joint condition across primes, coupled because the periods T_q share prime factors.

**Conjecture 13.9, what we can prove (Dec 24).**
- **Theorem 13.10 (proved, one-line p-adic algebra; checker section 6).** Let z1 ≡ z2 ≡ 1 mod p in Z[i], with p an odd prime, and write z_j = 1 + p·g_j and t = Re(g1 + g2). Then u(n) = n² + n + 2Re(z1^n) + 2Re(z2^n) ≡ n² + n(1 + 2pt) + 4 mod p², with discriminant D ≡ −15 + 4pt mod p².
  - If p does not divide 15 and −15 is a non-square mod p, then p is a certificate.
  - If p = 3 or 5 and t ≢ 2 mod p, then v_p(D) = 1, so (2n + 1 + 2pt)² ≡ D mod p² is impossible, and p² is a certificate.
  - Equal-norm, non-associate pairs in this class exist at every norm level one wants: (zw, z·w̄) with z, w ≡ 1 mod p and w not an associate of w̄ (for example (−20 − 21i, 29) for p = 7).
  - So infinitely many members of the Conjecture 13.9 family are proved zero-free, across infinitely many norms, by one modulus each. That is the clean subfamily. It is still a congruence class of root pairs.
- **The profinite zero set.** By Fact 13.1 the conjecture says that no ν in the profinite integers solves u(ν) = 0. At a prime q not dividing 2N, the condition reads: ν_q is a root, in Z_q, of x² + x + E_q(ν), where E_q depends on ν modulo the period T_(q^k). The prime factors of T_q (dividing q − 1 or q² − 1) are other primes ℓ, so the condition at q also reads the components ν_ℓ. The zero set is therefore the inverse limit of a system in which each prime's condition is coupled to the primes dividing q ∓ 1. A non-integer profinite zero would have to satisfy all of them at once. Proposition 13.8 and the bound |2Re(z̄1^k + z̄2^k)| / N^k < k² − k for k ≥ 2 rule out the negative integers. What remains are genuinely non-rational points, or twisted rational points in Bacik's sense.
- **Missing input (stated exactly).** An independence statement: for any finitely many components fixed, the events "the branch survives at q", over primes q in a Chebotarev class, fail for a positive proportion of q. Each such event has probability about 1/2 (Fact 13.2). This is the same kind of statement as the Exponential Local-Global Principle (Skolem Conjecture), which is open even for simple sequences. Bacik (2026) reduces a simultaneous version to p-adic Schanuel, and we could not adapt his argument to one non-simple sequence. So we leave Conjecture 13.9 open, with no counterexample: the sweep, Proposition 13.8 and the negative-index bound all point the same way.

**Theorem 13.5 (where Theorem G's mechanism works, proved).** Let p be an odd prime not dividing any N(z_j), and T_p the lcm of the orders of the z_j mod p (prime to p). Suppose P induces a bijection of Z_p, that is, P permutes Z/p and P' has no root mod p. Then on every branch n = r + T_p·t, the map t ↦ u(n) is an isometry of Z_p onto itself, so u is equidistributed mod p^k on every branch. Proof: z_j^(T_p) ≡ 1 mod p, so the exponential part changes by an element of p(t − s)Z_p between t and s. The map t ↦ P(r + T_p t) is an isometry because P is. Adding a perturbation that is strictly contracting keeps it an isometry, and an isometry of Z_p into itself is onto. For P = an + d this is exactly the condition p ∤ a, which is Theorem G at odd p.

**Theorem 13.6 (exact boundary, proved; one half rests on Theorem G).** For P in Z[x], the following are equivalent.
- (i) For every exponential part Σ 2Re(c_j z_j^n) with c_j, z_j in Z[i], the sequence u = P + Σ 2Re(c_j z_j^n) has a zero mod every m (so no congruence certificate).
- (ii) P(n) = ±n + d.

(ii) ⇒ (i) is Theorem G (PR #35) for m prime to the norms. For the other m it is only computer-checked (all m ≤ 60, random parts with even or odd norms).

(i) ⇒ (ii): if P is not ±n + d, we build an exponential part with a certificate.
- **deg P = d ≥ 2.** Take a prime p ≡ 1 mod d not dividing the leading coefficient. By Hermite's criterion, P is not a permutation of F_p, so some residue v is missed. Put z1 = 1 + p, z2 = 1 + pi and c1 = k, c2 = 1 with 2k + 2 ≡ −v mod p. Then u ≡ P(n) − v ≢ 0 mod p.
- **P = an + d, with a = 0 or an odd prime p | a.** Then u ≡ d + E mod p. The same choice of z gives u ≡ 1 mod p.
- **a = ±2^j, d odd.** u is odd.
- **a = ±2^j, j ≥ 2, d even.** Take z_j ≡ 1 mod 2^(j+2) and c with d + 2s ≡ 2 mod 2^(j+1). The residue 2 is neither 0 nor 2^j.
- **a = ±2, d even.** No constant exponential part works, since 2n covers all even residues mod 8. An exhaustive search found a one-term certificate mod 8 for each d mod 8 (z = −2 − 3i), which the checker re-verifies.

Checker: 400 random P (degrees 0 to 5, linear a in {0, ±2, ±3, ±4, …}) each get a verified certificate.

So "linear with a = ±1" is exactly the class where congruences can never help, whatever the exponential part. Every other polynomial part admits certificates for suitable exponential parts. For a fixed exponential part, whether one exists is the profinite-zero question of Fact 13.1. That holds in every case we tested and is open in general.

**Literature for 13.4 to 13.6 (checked Dec 23).**
- **13.4.** A one-prime discriminant test is textbook.
- **13.5 is known.** It is an instance of Anashin's theory of measure-preserving 1-Lipschitz maps of Z_p (V. Anashin, Ergodic transformations in the space of p-adic integers, arXiv math/0602083, and Anashin–Khrennikov, Applied Algebraic Dynamics, 2009). Their criterion: a map that is "uniformly differentiable modulo p" is measure-preserving iff it is bijective mod p and its derivative mod p never vanishes. That class covers polynomials plus exponentials z^(T t) with z^T ≡ 1 mod p, which is exactly our branch map. The polynomial case (P permutes Z/p^k for k ≥ 2 iff it permutes Z/p and P' has no root mod p) is classical (Lidl–Niederreiter, ch. 7). So 13.5 is not new, only applied here. Its isometry is also the mechanism of the survey's §5.3 proof for Eq (8).
- **13.6.** Hermite's criterion is textbook. We did not find the classification "congruences can never help iff P = ±n + d" stated in the 2026 survey (as far as the readable copy goes), in LICS 2022, in Bacik's 2026 local-global paper or in Anashin's work. It follows in a few lines from those classical facts, so treat it as an elementary observation, probably known to experts, not a discovery.
- **Not the same problem as Universal Skolem Sets.** Skolem along sparse or polynomial index sets (Luca–Ouaknine–Worrell, Universal Skolem Sets, LICS 2021) restricts which n are tested. Here P(n) is a polynomial coefficient on the root 1, so nothing there applies directly.

**What this means.**
- The degree > 1 block in section 12 is real for the anchor method (the extra p-adic zeros exist), but it is not an obstruction to settling these sequences. Degree 1 is the hard case, and degree >= 2 is easier, which is the reverse of what section 12 suggested.
- Theorem G is sharp in the polynomial degree: equidistribution, and with it the absence of certificates at primes not dividing a, is special to linear P.
- **Literature.** Lipton, Luca, Nieuwveld, Ouaknine, Purser and Worrell (LICS 2022) state the Skolem Conjecture (exponential local-global principle) for simple sequences and show it fails without simplicity using u_n = (2n+1)2^n, which has a linear coefficient. I did not find a discussion of degree >= 2 coefficients there, but I have not checked the wider literature (Bertók–Hajdu, Schinzel). Bacik (Twisted Rational Zeros and Local-Global Principles, arXiv 2609.16392, 2026) states the local-global conjectures for simple sequences, and his §5.2 heuristic needs simplicity because the term n has period p mod every prime p. Our Fact 13.2 refines that remark: the problem is that n hits every residue mod p, which n² does not. His conditional Theorems 5 and 29 (simultaneous zeros, under p-adic Schanuel) allow polynomial coefficients, but they do not separate degree 1 from degree ≥ 2. The 2026 survey (Bacik et al.) says that beyond linear polynomials Brumer-type results seem out of reach; that is a different (p-adic transcendence) question from the congruence question here. There is no overlap with Kalchuk (Nov 5) or Scaratti (Nov 24), whose sequences are of the Eq 13 type with linear P. The overlap with Kalchuk's Nov 28 coefficient family is still unknown (files unreadable).
- Not huge: congruence-certified sequences are the easy end of the Skolem problem. The value is in knowing where the hard end is (linear P, a = ±1).

## Reproduce

All checkers are standard Python 3 (PRs #18 and #19 also use sympy, #19 numpy). Quick modes:

    python3 -I check_skolem_inert_anchor_family.py           # PR #14, 1,202 certificates
    python3 -I check_skolem_inert_anchor_large_primes.py 1000 # PR #16 (100000 for the headline 1,666, slow)
    python3 -I check_skolem_split_prime_anchors.py 1000      # PR #17 (100000 for 1,918, slow)
    python3 -I check_skolem_joint_anchors.py                 # PR #18, primes below 300 (union for 2,278, about 9 min)
    python3 -I check_skolem_anchor_families.py               # PR #19
    python3 -I check_skolem_mod5_family.py                   # PR #20
    python3 -I check_skolem_level_anchors.py                 # PR #23, sections 5 to 7 of this note
    python3 -I check_skolem_n377_mod5_family.py              # independent checker for the N = 377 mod-5 family (section 12)
    python3 -I check_skolem_degree2_certificates.py 200     # section 13, degree >= 2 congruence certificates + Theorem 13.3 (about 2 min; default 40)
    python3 -I check_skolem_degree2_negative_index.py        # section 13, Propositions 13.7 and 13.8 (about 6 s)
    python3 -I check_skolem_degree2_boundary.py              # section 13, Theorems 13.4-13.6 (about 5 s)
    python3 independent-break-20261223/claimB.py degree2_sweep_n2_plus_n_norm3000.jsonl   # independent attack (see folder; claimA.py, selftest.py, structB.py too)
    python3 -I check_skolem_degree2_sweep.py                 # section 13 sweep, re-verifies 3,340 stored certificates (about 20 min; takes first/last row args)
    python3 -I check_skolem_writeup_edge.py                  # extra edge test of the Main Theorem (m > 1, t up to 5, negative a)

## Handoff for Codex Astra 2

- **Proved:** see Labels. This file is a self-contained write-up of PRs #14 and #16 to #23: one anchor principle (section 2), certificates for single sequences (section 3), families at one prime (section 4), and families for every past-frontier pair (sections 5 to 7).
- **Newest (section 13):** degree >= 2 polynomial parts bring congruence certificates back; 398 of 398 random zero-free cases and all 3,340 zero-free n² + n sequences over root pairs below norm 3000 certified, checkers independent of the search; Theorem 13.3 proves an exact mod-32 criterion for n² with z ≡ 1 mod 4 at every norm. Open there: prove the heuristic (no profinite zero for generic quadratic P) for some explicit infinite family beyond residue classes. Dec 23 later: an independent attack broke nothing; Theorem 13.6 classifies the polynomial parts where congruences can never help (exactly ±n + d); one prime alone settles only 23 of the 3,340, so the sweep is genuinely multi-prime. Latest: Prop 13.7 (a degree-2 one-sided sequence with no certificate, zero at n = −1 of its extension; expected), Prop 13.8 (that mechanism can't occur for equal-norm non-associate pairs), Conjecture 13.9 open (every zero-free equal-norm n² + n sequence has a certificate).
- **Open:** a literature check by someone who knows the Skolem-conjecture literature (Bertók–Hajdu, Schinzel) and the p-adic Skolem papers; whether the write-up is worth a short note; the 2,207 open finite-list cases.
- **Next step:** read sections 5 to 7 for errors, especially the proof of Theorem 10 (Γ ∩ F^(×2^e) = ⟨i⟩Γ^(2^e)) and the sign bookkeeping in Theorem 9. Then check section 8's comparison with Skolem Meets Schanuel against the paper itself.
- **Run the checkers:** see Reproduce.
