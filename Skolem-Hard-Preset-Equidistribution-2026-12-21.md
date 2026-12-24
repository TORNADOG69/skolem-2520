# Linear term ⇒ uniform distribution modulo every m: the Hard preset, Eq 13 and every sequence a·n + Σ 2Re(c_j z_j^n)

*2026-12-21. Draft, not submitted or published. Stacked on PR #34.*

Preset (SKOLEM tool, "New Hard order-6"): u(n) = n + 2 Re((4+i) X^n) + 68 Re(Y^n), X = −4+7i, Y = 8+i, giving 76, 499, 4134, 37393, … .

## Theorem (proved)

For every integer m ≥ 2 and every residue c, the set of n ≥ 0 with u(n) ≡ c (mod m) has natural density exactly 1/m. In particular m | u(n) for infinitely many n, for every m.

**Corollary 1 (proved).** No modular invariant exists for the preset: there is no m with u(n) ≢ 0 mod m for all n. So no congruence argument (a Skolem-conjecture or MSTV-style certificate, a CRT sieve like PR #7 and #12, or any finite set of p-adic conditions) can ever show the preset is zero-free. Congruences can only pin down which residue class a zero would have to lie in. That is exactly what PR #7's "n ≡ 4 mod 48" is.

**Corollary 2 (proved; not new).** In the profinite integers the preset has exactly one zero ẑ. This was already used in PR #12 (the profinite zero ν) and built prime by prime in PRs #16–#18 via the digit lemma of #6/#12. What's added here is a uniform proof, including the 2-adic part: the 2-adic zero is unique, ẑ ≡ 3604 mod 2^12. Every other p-adic part is fixed by the smaller primes. Its 5-adic and 13-adic parts are PR #11's ζ5 and ζ13. A real zero exists iff some positive integer is close enough to ẑ at 5 and 13 (PR #11, Theorem A). The question is purely archimedean, which agrees with #30's diagnosis.

**Context (literature).** The 2026 Skolem/Positivity survey already states, as its Proposition 53, that the sibling sequence Eq (8)/(13) (same roots X, Y, coefficients 2 and 4) has zeros modulo every m ≥ 2. Its §6.3 also describes Eq 13's sixteen 17-adic zeros, one per branch. I couldn't read the proof of Prop 53, because the host is not reachable from here. So for this shape, "zeros modulo every m" is known to the experts, and the Hard preset version is the expected analogue. The Exponential Local-Global Principle (Skolem's conjecture as used for LRS; Bertók–Hajdu; Conjecture 27 in the 2026 Skolem/Positivity survey) is stated for simple sequences only. The survey notes it fails for non-simple ones, and its example is a sequence with a polynomial factor 2n+1. The preset is non-simple, because the root 1 is double, but it has no polynomial factor. So nothing here contradicts a stated conjecture. What's added here: the exact density 1/m for every residue (not only 0), and the general Theorem G below. The mechanism is standard: a linear term makes p-adic interpolation an isometry. **Update Dec 23:** the survey's §5.3 uses exactly this mechanism for its order-4 example Eq (8), u_n = (1+4i)^n + (1−4i)^n + n: since u_n − n is periodic mod m, one picks n digit by digit with n ≡ −(u_n − n) mod m, which gives zeros mod every m. So Theorem G's mechanism is known (survey §5.3). What is added here is only the general statement, the exact density 1/m, and the p = 2 case. I still couldn't read Prop 53 itself (the stored copy of the survey I could reach cuts off before it). Novelty hasn't been checked by an expert.


**Prior work on Eq 13 (added Dec 23).** The Eq 13 proof on main was not the first.
- Andrii Kalchuk posted an elementary zero-freeness certificate for an order-six instance on Zenodo on Nov 5, 2026 (DOI 10.5281/zenodo.23964822). It uses congruences mod 3, 4, 16 and 23 plus a binomial lifting lemma. The record doesn't print the formula, but it describes the open order-6 case from the survey and from Nieuwveld's thesis, so it is almost certainly Eq 13.
- Kalchuk followed with a Lean formalization and a "coefficient-family extension" on Nov 28 (DOI 10.5281/zenodo.24614180). Its files can't be read from here, so any overlap with our constructed families (#6, #14, #19–#23) is unchecked.
- Daniele Scaratti posted a proof with Lean sources on Nov 24, 2026 (DOI 10.5281/zenodo.24507476): an odd multiple of 12, then 23-adic.
- The Dec 11 note on main (DOI 10.5281/zenodo.25076696, aiXiv 2612.03712) uses the same mechanism and came after both.

## Theorem G (proved): the general statement

Let u(n) = a·n + Σ_j 2Re(c_j z_j^n) with a ∈ Z and c_j, z_j ∈ Z[i] (any norms, units or not). Then for every m coprime to a and every residue c, the set of n ≥ 0 with u(n) ≡ c mod m has natural density exactly 1/m.

The proof is Steps 1–4 below, with three remarks.

- At an odd prime p ∤ a, fix an embedding Z[i] → Z_p (split) or Z_p[i] (inert). A root that's a non-unit there contributes ≡ 0 mod p^k once n ≥ k, so it drops out. The unit roots and the linear term then give the isometry of Step 1 (v_p(a·T·s) = v_p(s)).
- At 2 (when a is odd), every unit z of Z_2[i] has z² ≡ 1 mod 2. So v_2(z^4 − 1) ≥ 5/2 > 1, and v_2(z^d − 1) ≥ v_2(d) + 1/2 for 4 | d. Each 2Re(·) is an integer, so its valuation is at least v_2(d) + 1. Non-units drop out for n ≥ 2k. Also z² ≡ 1 mod 2 gives 2Re(c z^{r+2}) ≡ 2Re(c z^r) mod 4. So u(r), u(r+1), u(r+2), u(r+3) ≡ a·r + {0, a, 2a, 3a} + (2ε, 2ε', 2ε, 2ε') mod 4, which is a permutation for a odd.
- The factor 2 in 2Re matters at p = 2. Both the Hard preset and Eq 13 have it.

**Corollary 3 (proved).** These have zeros modulo every m ≥ 2:

- Eq 13 (proved zero-free on main, and earlier by Kalchuk and Scaratti; see below),
- every certified member of PR #14's test list (2,278 sequences),
- every a = 1 member of the families of PRs #19–#23 (for example n + 2Re((A+B₁i)(−18+i)^n) + 2Re((A+B₂i)(−17+6i)^n) with A odd, proved zero-free at p = 17).

So each is a zero-free LRS with no modular invariant. The only non-simplicity is the double root 1, and there's no polynomial factor (compare the survey's Example 28, which uses a factor 2n + 1). For these classes, the only finite certificates possible are p-adic rational anchors (the profinite zero has a rational p-adic coordinate) plus a size argument. No congruence certificate can exist. This explains the slow decay of PR #24's open fraction: an anchor at p is a coincidence event.

## Proof (Hard preset; Theorem G is the same with the remarks above)

Write u(n) = n + (4+i)X^n + (4−i)X̄^n + 34Y^n + 34Ȳ^n. All coefficients are in Z[i].

**Step 1. Odd p with p ∤ 65.** In Z_p[i], X, X̄, Y, Ȳ are units. Let T = T_p be p−1 if p ≡ 1 mod 4 and p²−1 if p ≡ 3 mod 4. Then α^T ≡ 1 mod p for each root α. Fix r mod T, and compare n = r + Tt with n' = r + Tt' where t' > t and s = t'−t. Then u(n') − u(n) = Ts + Σ c α^n (α^{Ts} − 1). Since p is odd and α^T ∈ 1 + pZ_p[i], we get v_p(α^{Ts} − 1) ≥ 1 + v_p(s). T is prime to p, so v_p(u(n') − u(n)) = v_p(s) exactly.

So on each class r mod T, the map t mod p^k ↦ u(r+Tt) mod p^k is well defined and injective, hence a bijection of Z/p^k. Each residue c mod p^k is hit by exactly one class of n mod T·p^k inside each class r mod T. This class is a function n mod p^k = φ_{p,k,c}(n mod T_p). Every prime factor of T_p divides p²−1, so it is smaller than p.

**Step 2. p = 5 and p = 13.** X = −(2−i)(3−2i) and Y = (2−i)(3+2i). At the place 2−i ↦ 0 over 5 (i ↦ 2), X^n and Y^n are ≡ 0 mod 5^n. So u(n) ≡ H5(n) = n + (4−i)X̄^n + 34Ȳ^n mod 5^n, with X̄ and Ȳ units of order dividing 4 mod 5. At 3−2i ↦ 0 over 13 (i ↦ 8), u(n) ≡ H13(n) = n + (4−i)X̄^n + 34Y^n mod 13^n, with units of order dividing 12. This is PR #11's reduction. Step 1 applies verbatim to H5 with T = 4 and to H13 with T = 12, for n ≥ k.

**Step 3. p = 2.** In Z_2[i], v_2(X^4 − 1) = v_2(X̄^4 − 1) = 4 and v_2(Y^4 − 1) = v_2(Ȳ^4 − 1) = 5, normalised so v_2(2) = 1. Since these exceed 1, v_2(α^d − 1) = v_2(α^4 − 1) + v_2(d/4) ≥ v_2(d) + 2 for 4 | d. So for 4 | d, v_2(u(n+d) − u(n)) = v_2(d). On each class r mod 4, u is a 2-adic isometry of r + 4Z_2 onto u(r) + 4Z_2. Also u(0), u(1), u(2), u(3) ≡ 0, 3, 2, 1 mod 4, a permutation, and u(n) ≡ n mod 2. So n mod 2^k ↦ u(n) mod 2^k is a bijection of Z/2^k for every k. The period of u mod 2^k is 2^k.

**Step 4. Combining.** Let m = ∏ p^{k_p}. Let L be the least common multiple of the periods: 2^{k_2}; T_p p^{k_p} for odd p ∤ 65; T·p^{k} for 5 and 13 (on n ≥ max k). Write n mod L by CRT as its components at each prime dividing L. Go through the primes dividing m in increasing order. The condition u(n) ≡ c mod p^{k_p} fixes n mod p^{k_p} as a function of n mod T_p (no input at 2). That input is made only of components at smaller primes, which are already chosen. So exactly a 1/p^{k_p} fraction of the choices for the p-component survive, independently of the earlier choices. The total fraction is 1/m. ∎

Corollary 2 follows from Step 4 and compactness. The same increasing-prime recursion gives a unique compatible system of components, and Step 3 makes the 2-component unique.

**Break attempt.** I looked for the three weak spots.

- p = 2: v_2(α^4−1) ≥ 3 is needed for the isometry, and it holds with room to spare.
- Primes dividing the roots: only 5 and 13, both handled by #11's reduction with an n ≥ k pre-period. That doesn't change densities.
- Cycles in the "depends on smaller primes" order: T_p's prime factors are below p for p ≥ 3, and 2 depends on nothing.

As a negative control, I removed the n term. Then the exponential part is never 0 mod 7 and is badly non-uniform mod 3, 4 and 8. So the linear term is what drives the theorem, and the checker isn't vacuous.

## Follow-up (Dec 23): how far anchors still reach on PR #24's list

Theorem G leaves p-adic anchors as the only finite certificates for PR #14's test list. So I pushed the joint-anchor search (PR #18's Theorem A) from primes below 10,000 to primes below 100,000.

PR #18's exact test capped the cyclotomic order at 20,000. I replaced it with an uncapped exact test from Mann's theorem (1965): a minimal vanishing ℚ-linear sum of k ≤ 8 roots of unity has all ratios of order dividing 2·3·5·7 = 210. So S(r) = 0 exactly iff each class of terms whose ratios have order dividing 210 sums to 0 in ℚ(ζ_g), with g = gcd(210, D). On 27,375 exact-zero classes at small primes, the new test agrees with the old one.

- **Computer-checked (exact):** 13 more sequences are certified zero-free (2,278 → 2,291 of 4,485). Their joint anchors are at primes 10,343 to 98,773. 2,194 cases are still open.
- **Independent check:** each of the 13 passes no zero for n ≤ 200, a p-adic profinite-zero part ≡ 0 mod p³, and 20 random valuation tests v_p(u(n)) = v_p(n) (`anchor-run-20261223/verify_new.py`).
- **Reading:** ten times the prime range gave 13 new cases. That matches the heuristic that anchors are rare coincidence events (expected count growing like log log P). So more anchor search is not a route to the open cases.
- **Reproduce:**
  - full run, about 50 min on 4 cores: `python3 anchor-run-20261223/run.py 100000 <part> 4 <seconds>` for part = 0..3 (resumable);
  - check: `python3 -I anchor-run-20261223/verify_new.py`, which reads `anchors_100000.jsonl`.

## Follow-up 2 (Dec 23): no open case reduces, and the one inequality that would finish them

**Proposition R (proved).** Let (z₁, z₂) be a past-frontier pair (PR #24 §1; this includes the Hard preset's X, Y), and let u(n) = a·n + 2Re(c₁z₁ⁿ) + 2Re(c₂z₂ⁿ) with a, c₁, c₂ ≠ 0.

(a) The group generated by z₁, z̄₁, z₂, z̄₂ modulo units has rank exactly 3. Its only relation is z₁z̄₁ = z₂z̄₂. Equivalently, 1, θ₁/π, θ₂/π are ℚ-linearly independent, where θ_j = arg z_j.

*Proof.* Write the exponent vectors over Gaussian primes as z₁ = A + B and z₂ = A + B̄. Here A collects the agreeing primes and B the disagreeing ones (PR #24, Lemma 1). Both parts are nonzero, and A, Ā, B, B̄ have disjoint supports. If αz₁ + βz̄₁ + γz₂ = 0, then the A-part gives α + γ = β = 0, and the B-part gives α = β + γ = 0. So z₁, z̄₁, z₂ are independent, and z̄₂ = z₁ + z̄₁ − z₂. ∎

(b) For every L ≥ 1 and r, the subsequence n ↦ u(Ln + r) is again of the same type:
- roots 1 (double) and z₁ᴸ, z̄₁ᴸ, z₂ᴸ, z̄₂ᴸ, pairwise distinct because no ratio is a root of unity;
- all coefficients nonzero;
- 4 dominant roots at infinity, 3 at each place over p | N, 5 elsewhere.

So no member and no residue-class subsequence falls under the known decidable cases (Bilu et al., arXiv 2501.16290, Theorems 1.4 and 1.6):
- at most 2 dominant roots at a finite place, or at most 3 at infinity (MSTV);
- at most 4 distinct roots (Bacik);
- simple sequences (Skolem Meets Schanuel).

By (a), no multiplicative relation is left that could merge terms. So none of the 2,194 open cases, and not the Hard preset, reduces to a case with 3 or fewer dominant terms at any place. The sort the coordinator asked for comes back empty, for a structural reason that holds for the whole class.

(c) **The inequality that would finish them.** Put w_j = z_j/√N and f(n) = Re(c₁w₁ⁿ) + Re(c₂w₂ⁿ). Then

    u(n) = 0  ⇔  |f(n)| = |a|·n / (2·N^{n/2}).

By (a), (nθ₁, nθ₂) is equidistributed on the 2-torus, and the curve Re(c₁e^{ix}) + Re(c₂e^{iy}) = 0 is never empty. So there's no geometric obstruction. Record minima of |f(n)| fall like 1/n (checked for the Hard preset up to n = 2·10⁶; n·|f(n)| stays between 19 and 79).

What would finish any one sequence: an effective lower bound |f(n)| ≥ e^{−κn} for n ≥ n₀ with κ < ½ log N, plus an exact check below n₀. For the Hard preset, PR #12 already covers n < 10^4341328. f is a sum of four unit-circle algebraic numbers with no relation beyond (a). Baker's method gives effective bounds only for two terms, and the Subspace Theorem gives finiteness without a bound. Exactly this gap is what keeps the whole class past the frontier.

(d) **Same torus as the order-10 Positivity example.** The survey's eq (16) has u_n = w_n² − 2ⁿ with w_n = 2Re((2+3i)ⁿ((1+2i)ⁿ + 2(1−2i)ⁿ)). This equals 2Re Xⁿ + 4Re Yⁿ = (Eq13(n) − n)/2, with the same X = −4+7i and Y = 8+i. So the survey's two open order-6/order-10 problems and the Hard preset all ask how close (nθ₁, nθ₂) gets to a curve on the same torus. The survey authors probably built it that way, so this is an observation, not a result.

- **Proved:** (a), (b), the equivalence in (c).
- **Checked:** the rank and place counts for all 11 pairs and the Hard preset; record minima for the Hard preset to 2·10⁶; the identity in (d). Run `python3 -I check_skolem_no_reduction.py` (about 2 s).
- **Literature claim:** that no published effective result covers four dominant unit-circle terms with rank-3 roots. This follows Bilu et al. 2025's frontier, as in PR #24.

## Follow-up 3 (Dec 23): the Dec 2026 decidability claims, and what they would give the Hard preset

Two unrefereed preprints claim the missing archimedean input:
- arXiv 2612.33319 (Dec 15; "GPT-6.3 Astra, piloted by Francesco Baccetti"; Lean at github.com/fcescob/skolem) claims Skolem in every order, the full zero set, and Positivity for simple sequences.
- arXiv 2612.20630 (Kun He, Wenjie Jian, Dec 13) claims Positivity for simple sequences.
- arXiv 2612.20482 (Wenjie Jian, Kun He, Dec 13, "Decidability of the Skolem Problem for Integer Linear Recurrence Sequences", 62-page research draft; read Dec 24, abstract only, because the full text hit the fetch-service limit twice). It claims a uniform algorithm for the full zero set in every order, repeated roots included. The algorithm splits into residue classes and searches for proofs that bound the exceptional indices; termination comes from a saturated-model argument (a failed search would give an infinite zero). Its stated inputs are a joint prime-counting independence claim, finite matrix obstructions, Witt-vector interpolation, and one computer-checked assertion excluding a "four-terminal crossing rule". The comments say GPT-6.3 Astra produced the core proof, pending independent review. The abstract says there is no practical running-time bound and gives no explicit bound. So, like the other two claims, it would make the Hard preset decidable in principle (if correct) and gives nothing explicit for it.

Both rest on OpenAI's Dec 11 "Vojta's conjecture and strong Bombieri–Lang" (openai/math). arXiv was rate-limited from here, so I read the code instead (read only, nothing run or installed).

**What is assumed (read from the code).**
- `Audit.lean` in fcescob/skolem states:
  - `decision`: a `ComputablePred` for "some term is 0";
  - `zero_set`: a computable list of exceptional indices plus progressions;
  - `uniform_bound`: computable P(N), B(N, M) such that a zero exists iff one exists at n ≤ B(N, M), with the zero set periodic mod P(N) past B;
  - `positivity`.
- The file itself checks that these depend only on `propext`, `Quot.sound` and `Classical.choice`. So nothing is taken as an axiom. Everything is meant to be a Lean proof, provided OpenAI's library is a proof.
- The single arithmetic input is `OAI.NumberTheory.EffectiveVojta.Jacobian.integer_jacobian_bound : IntegerJacobianBound` (openai/math rev 0a7d702, `Jacobian/IntegerBound.lean`). It is transferred to number fields by `transfer_of_integerJacobianBound`, and `Effective/UnitBound.lean` turns it into a computable bound via a proof search.
- `IntegerJacobianBound := IntegerJacobianEstimate 100` (`Jacobian/IntegerEstimate.lean`). The estimate applies only when **H ≥ exp^[100](n + c)**, with n ≥ 10 the dimension/degree bound. It also needs x to avoid all relations of degree up to exp^[100](n).
- So the input is effective only beyond a tower of 100 exponentials. In OpenAI's words: "An absolute tower height … No effort is made to optimize it."

**What it would compute for the Hard preset.** The order is 6. The coefficients are 10, −19, 532, −5267, 8970, −4225, and the initial values run up to 1,799,543, so M = 1,799,543. The algorithm would compute B(6, 1,799,543) and P(6), then check every n ≤ B (plus one period).

**Derived independently: why the cutoff can't meet #12.** A zero n gives an exact vanishing of the 5-term sum x = (n, (4+i)Xⁿ, (4−i)X̄ⁿ, 34Yⁿ, 34Ȳⁿ). By Proposition R(a) it has no vanishing subsum, and its log-height is H ≍ (n/2)·log 65. Any Vojta/Subspace-type noncancellation bound has the shape "for H ≥ H₀, a non-degenerate vanishing (or e^{−κH}-small) S-unit sum is impossible". Here H₀ ≥ exp^[100](10).

#12's range is n < 10^4341328 = exp(exp(16.1)) ≈ exp^[3](2.78), which is about 97 exponentials short. No finite search can close that gap. The same holds for the order-10 Positivity range of #31 (n < 9·10¹⁸) against a positivity cutoff of the same tower type.

- **Read, not run:** the statements, imports and the tower height 100 are quoted from the Lean sources. I didn't build them, so I haven't confirmed the axiom check.
- **Proved here (elementary):** the comparison of ranges.
- **Guess:** that the proof search's B(6, M) is at least of the size of the threshold. The estimate is vacuous below exp^[100](10), so B can't be smaller there by this route. I haven't traced the search's output.
- **Bottom line:** if OpenAI's library and fcescob/skolem are both correct, the Hard preset and the order-10 case are *decidable*. But neither is *decided* in practice: the cutoff is a tower of about 100 exponentials, and no computation reaches it. An unconditional resolution still needs either a usable explicit bound, or a version of the Jacobian estimate with tower height about 2 or 3.

## Labels

- **Proved:** the Theorem, Theorem G, Corollaries 1–3 (Corollary 2 restates #12).
- **Computer-checked (exact integer arithmetic):**
  - v_2(α^4−1) = 4, 4, 5, 5.
  - u(0..3) mod 4 is a permutation.
  - α^{T_p} ≡ 1 mod p, and T_p has only smaller prime factors, for all odd p < 3000 other than 5 and 13.
  - The 5 and 13 reductions hold mod p^30.
  - Exact equidistribution (every residue class has exactly L/m members in a period) for every m ≤ 400.
  - An explicit 910-digit n with ∏_{p<100} p^25 | u(n), built by the recursion and verified directly.
  - Theorem G checked exactly on Eq 13 and 24 random instances (including roots divisible by 1+i, by 3 and by a split prime), for every m ≤ 40 coprime to a. The negative control fails when 3 | a and m = 3, as it should.
- **Guess / not claimed:**
  - Whether the preset has a zero. As before, heuristically no, and #12 excludes n < 10^4341328.
  - Novelty. The Hard-preset statement is the expected analogue of the survey's Prop 53. Theorem G's mechanism is known: the survey's §5.3 proof for Eq (8) uses it (read Dec 23). I found no source stating it in this generality, which is all that is new here.

## Reproduce

    python3 -I check_skolem_hard_preset_equidistribution.py        # m <= 150 for the preset, Theorem G tests; about 45 s
    python3 -I check_skolem_hard_preset_equidistribution.py 400    # m <= 400, about 10 min

Standard library only.

## Handoff for Codex Astra 2

- **Proved here:** Theorem G. Every sequence a·n + Σ 2Re(c_j z_j^n) over Z[i] is uniformly distributed modulo every m coprime to a. So for a = ±1 (the Hard preset, Eq 13, PR #24's test list) every congruence or certificate route is closed for good.
- **Open:** the preset itself. Its whole difficulty is archimedean: approximating ζ5 and ζ13 simultaneously to about n/2 digits (#11). No proved effective tool reaches past #12 (#30).
- **Exact next step, if you want one:** compare with the survey's Proposition 53 proof (§8.3), which wasn't reachable from here (Dec 22). If it already proves Theorem G's mechanism, relabel Theorem G as known. Don't look for congruence certificates for PR #24's open cases: none exist (Theorem G). Anchors to 100,000 added only 13 (Follow-up), so the open 2,194 need an archimedean idea, like the Hard preset. Follow-up 2 gives that idea's exact target (an effective bound |f(n)| ≥ e^{−κn}, κ < ½ log N) and proves no open case reduces to a known decidable case.
- **Do not** spend time on more congruence sieves for the Hard preset. This theorem says they can't finish.
