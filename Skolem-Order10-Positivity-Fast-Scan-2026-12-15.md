# The survey's order-10 Positivity instance: no negative term below 9·10^18

2026-12-15. Stacked on PR #25 (which is stacked on #22). Survey eq. (16), §8.4:
u_n = w_n² − 2ⁿ, w_n = 2Re(Xⁿ) + 4Re(Yⁿ), X = −4+7i, Y = 8+i. Survey: checked to 10⁶. PR #22: 10¹¹.

## Result

**u_n > 0 for every 0 ≤ n < 9·10¹⁸** (computer-checked with a stated error budget; not a proof of Positivity).

This raises #22's range by a factor of about 10⁸. It also replaces #22's evidence: #22's shipped flag list
misses 8 indices with |g| below 10⁻⁶ (see Correction), so #22's own certificate had a hole, though its claim
is still true.

## Why it's fast: a square-root-time search

w_n = 2·65^(n/2)·g(n) with g(n) = cos(nθ₁) + 2cos(nθ₂), θ₁ = arg X, θ₂ = arg Y. A negative term needs
|g(n)| < ½(2/65)^(n/2), which is below 10⁻²⁹⁹ once n ≥ 400. #22 evaluated g at every n. This scan doesn't.

Pick q with qθ₁ and qθ₂ both close to 0 mod 2π (a simultaneous approximation, found with LLL), and call the
small residual vector Δ. Every n < N is r + mq with r < q and m < M = ⌈N/q⌉, and the angle vector of n is the
angle vector of r plus mΔ. Since |∇g| ≤ √5,

    |g(r)| ≤ |g(n)| + √5 (M − 1) |Δ|.

So the n < N with |g(n)| < s all come from r < q with |g(r)| < s + √5(M − 1)|Δ|. Repeating this down 47 levels
(each step roughly halves the range) leaves a brute-force base of 1,173,572 indices; a depth-first expansion
then visits only the indices whose g is small at every level. Work grows like N^0.6 in practice:
10¹¹ takes 0.3 s, 10¹⁵ takes 42 s, 9·10¹⁸ took about 15 minutes on four cores (1.69·10¹¹ evaluations of g), where evaluating every n
would take thousands of core-years.

**Covering lemma (proved).** Let S_j be the set the program keeps at level j. If the computed g is within
10⁻¹⁴ of the true g, then S_j contains every n < N_j with |g(n)| < s_j − 10⁻¹⁴. Induction from the base,
using the inequality above and s_{j+1} ≥ s_j + √5(M_j − 1)|Δ_j| + 2·10⁻¹³. The checker verifies these
inequalities for all 47 levels with Δ_j computed in exact integers.

**Error budget.** Angles are n·A_i mod 2¹²⁸ with A_i = θ_i/2π rounded to 128 bits (exact integer
arithmetic), then the top 64 bits go to double precision. For n < 9·10¹⁸ the angle error is under 1.8·10⁻¹⁵
and the error in g under 6.5·10⁻¹⁵ < 10⁻¹⁴ (libm cos within one ulp). A Python re-run of the same pipeline on
20,000 random n agrees with 60-digit g to within 2.5·10⁻¹⁵.

**Conclusion of the run.** The top level used s₀ = 10⁻¹². So every n < 9·10¹⁸ that was not reported has
|g(n)| ≥ 10⁻¹² − 10⁻¹⁴. Reported n with computed |g| ≥ 10⁻¹⁴ have |g| > 3·10⁻¹⁵. The 30,800 reported n with
computed |g| < 10⁻¹⁴ were recomputed at 60 digits; the smallest is |g| = 1.6·10⁻¹⁹ at n = 5,029,155,584,456,635,671. All of these are
astronomically above ½(2/65)^(n/2). Together with the exact check for n < 400, u_n > 0 for all n < 9·10¹⁸.

The smallest |g| found, about 1.6·10⁻¹⁹ at N ≈ 9·10¹⁸, is consistent with the ~1/N expected for a two-angle orbit near
a curve. Nothing here looks special.

## Validation

- On n < 4·10⁹ the scan's reported set (|g| < 10⁻⁶) is identical to a brute-force run of the same program
  (1,365 indices).
- On n < 10¹¹ it reports 34,329 indices with |g| < 10⁻⁶ and finds #22's closest approach
  (|g| = 4.05·10⁻¹¹ at n = 5,387,306,580).

## Correction to PR #22

#22's shipped list `survey_order10_flags_1e11.txt` misses 8 indices with true |g| < 8.9·10⁻⁷, which its error
budget says must be flagged: 98504856, 102921903, 25074344920, 25076261379, 50048781260, 50051374899,
75023048725, 75029040675. #22's own scanner flags the first two when rerun, so the list was assembled
incompletely (the misses sit near the starts of the run's quarter chunks). All 8 have |g| ≥ 7.1·10⁻⁸, so
#22's claim (no negative term below 10¹¹) is true; this PR re-establishes it independently.

## OpenAI's December abc and Schanuel results: what they give here

The user asked whether OpenAI's recent abc and Schanuel claims (github.com/openai/math, commit 0a7d702,
Dec 12 2026, paper "The abc conjecture", Dec 11 2026) can be used. Read strictly, they give an explicit but
astronomically large bound for this instance, and nothing that closes it.

**The abc statement.** `lean/ComparatorChallenges/EffectiveABC.lean`, theorem `log_radical_bound`: for
0 < η < 1/2 and coprime positive a + b = c with log c ≥ H(η), log rad(abc) > (1 − η) log c. Here
H(η) = 2^(D³), D = 2^(W⁵⁰), W = 2^⌈64000/η⌉. The same file's `explicit_abc_bound` has the constant 3^H(η/(1+2η)),
which is worse, and `optimal_multiplier`/`primrec_optimum` say the best constant is computable but give no value.
Sutherland's independent replay reportedly passed this challenge (#27 cites it; OpenAI's abc set was reported as
3 of 4 passing, the failure being a different file, MinimalFourTermException). A Lean pass checks that OpenAI's
library proves the formal statement. It is not a referee report on the paper.

**Applied to this instance (proved modulo that theorem).** A negative term needs |Re V| < 2^(n/2 − 1), where
w_n = 2Re V, V = (2+3i)ⁿE, E = (1+2i)ⁿ + 2(1−2i)ⁿ (#29). Re V ≠ 0 (w_n mod 7 never vanishes) and Im V ≠ 0
(else |Re V| = |V| ≥ 65^(n/2)). With d = gcd(Re V, Im V), the triple a = (Re V/d)², b = (Im V/d)², c = |V|²/d² is
coprime. Since rad(c) divides 13·N(E) ≤ 117·5ⁿ and |V|² = 13ⁿN(E) ≥ 65ⁿ,

    log R − log c ≤ log|Re V| − log|V| + log 117 + n log 5 ≤ −κn + log(117/2),   κ = ½ log(65/2) − log 5 = 0.1312,

whatever d is. With η = 1/40 and log c ≤ n log 65 + log 9 this gives log R < (39/40) log c for every n ≥ 200
(checker step 6). Also c ≥ 65ⁿ/|Re V|² > (65/2)ⁿ, so log c > 3.48n. Hence a negative term with
n ≥ H(1/40)/3.48 would contradict `log_radical_bound`. H(1/40) = 2^(2^(3·2^128000000)).

So, modulo OpenAI's unrefereed theorem, the instance's negative terms (if any) lie in an explicit finite range,
and Positivity for it is decidable in principle. The range left, 9·10¹⁸ ≤ n < H(1/40)/3.48, is far beyond any
computation. The margin is thin (log R/log c tends to 0.969), so no choice of η near 1/2 helps. This is not a
proof of Positivity.

**Hard preset.** #27 already applies the same theorem (η = 1/10): zeros can only lie in
10^4341328 ≤ n < H(1/10). Nothing new here.

**p-adic Schanuel** (`PadicSchanuel.lean`, `trdeg_ge_rationalRank`, on the p-adic exponential disk). This is the
exact premise of Codex #15, which already pins OpenAI's statement. So #15's transcendence of the 5- and 13-adic
anchors now reads "proved modulo OpenAI's unrefereed p-adic Schanuel". As #15 says, transcendence alone gives no
bound and excludes no zero. We did not confirm that Sutherland's replay covered this p-adic file.

**p-adic log measure** (`PadicLogarithms.lean`, `logarithmMeasure`): the constants are existential (∃ C, ∃ H₀),
so it is ineffective, and its shape 2^((log H)^C) is weaker than Yu's proved bounds that #30 already showed fall
short. The curve-period approximation results (`CurvePeriodApproximation.lean`) carry o(1) exponents, also
ineffective. Neither gives a finite check for either instance.

## Follow-up (Dec 23): the curve is the graph of an involution, Baker works near every algebraic point, and why that can't cover the curve

Not a scan. Three facts about the curve C: f(x, y) = x + y + 2xy + 2 = 0 on the torus (PR #25 section 0), and what they say about where the difficulty sits. No new range of n is claimed; positivity is still open.

**Fact 1 (proved, elementary).** f(x, y) = (1 + 2x)(y − M(x)) with M(x) = −(x + 2)/(2x + 1). M preserves the unit circle, M∘M = id (its matrix squares to −3·I), and its fixed points are the roots of x² + x + 1, so ω and ω². On |x| = 1 we have |1 + 2x| ≥ 1, with equality only at x = −1. So

  |f(αⁿ, βⁿ)| ≥ |βⁿ − M(αⁿ)|  and  u_n < 0 ⟹ |βⁿ − M(αⁿ)| < (2/65)^(n/2).

A negative term needs βⁿ to agree with one explicit circle involution of αⁿ to about 0.87n digits. PR #25's four torsion points are exactly the two fixed points (ω, ω), (ω², ω²) and the 2-cycle (−1, 1), (1, −1) of M.

**Theorem P2' (proved, constants not computed).** Let F be any finite set of points of C with algebraic coordinates. There are effective κ_F, n_F such that a negative term u_n with n ≥ n_F keeps (αⁿ, βⁿ) at angular distance at least (en)^(−κ_F) from every point of F, apart from at most one exceptional n per point of F, and that n has (αⁿ, βⁿ) exactly on C, so w_n = 0. Whether w_n = 0 ever happens is a Skolem question for an order-4 sequence, which is decidable (Mignotte–Shorey–Tijdeman–Vereshchagin).

*Proof.* At (x0, y0) in C, write αⁿ = x0e^(iu), βⁿ = y0e^(iv). Then f = i(au + bv) + R with |R| ≤ 2.5(u² + v²), a = x0(1 + 2y0), b = y0(1 + 2x0). Since f vanishes along C, which passes through (x0, y0) inside the torus, t = b/a is real (and algebraic). So |f| is small only if the real linear form u + tv is small, and

  u + tv = −i[n(log α + t log β) − log x0 − t log y0 − 2πi(k1 + t k2)],

a linear form in log α, log β, log x0, log y0, log(−1) with algebraic coefficients of height O(log n). Baker's theorem (general algebraic coefficients) gives |u + tv| ≥ (en)^(−κ) whenever it is nonzero. If it vanishes for two values n ≠ m, subtracting gives log α + t log β ∈ 2πi(Q + tQ), which Baker's linear-independence theorem rules out because α, β and −1 are multiplicatively independent. If it vanishes for one n with t irrational, Gelfond–Schneider forces βⁿ = y0 and αⁿ = x0. For t rational it is an exact multiplicative relation. In both cases (αⁿ, βⁿ) is on C. The rest is PR #25's P2 argument. ∎

PR #25's P2 is the case where F is the four torsion points. P2' says the obstruction is not tied to torsion: near any fixed algebraic point, Baker settles it.

**Obstruction O (a heuristic about one strategy, not a theorem).** Can finitely many base points, or base points chosen as n grows, cover the whole curve? The exclusion radius around a base point of height h is about exp(−K h² log n / 2), with K Baker's constant (at least about 10² even with Laurent's sharpest two-logarithm bound, in practice 10⁶ to 10¹⁰), because Baker–Wüstholz-type bounds multiply the heights of x0 and y0. Algebraic points of C of height up to h are spaced roughly e^(−ch) apart. Covering needs exp(−Kh² log n/2) ≥ e^(−ch), so h ≤ 2c/(K log n), which is below 10⁻³ for every n past the scan. By the Bogomolov property (Zhang; Bombieri–Zannier), C is not a torsion coset, so its non-torsion points have height bounded below by a fixed ε0 > 0. So no growing family of base points works. This is the precise sense in which the problem is "4 dominant roots": the near-miss set is a curve, local Baker covers only points, and the heights cost more than the points gain.

**What would work instead.** A bound for |βⁿ − M(αⁿ)| uniform along the curve. That is a Lang–Waldschmidt-type statement for one explicit circle involution, which is PR #25's (L) in a sharper form. Nothing in the literature we can reach gives it effectively. Evertse's Subspace Theorem bound gives it ineffectively.

**Literature and credit.** Fact 1 and P2' use only Baker, Gelfond–Schneider, MSTV and Bogomolov (Zhang; Bombieri–Zannier). Nothing here overlaps with Kalchuk or Scaratti, whose work is on Eq 13. The survey poses this instance as open, and we found no effective uniform bound for it. One new unrefereed claim bears on it: He and Jian (arXiv 2612.20630, Dec 13 2026) claim that Positivity is decidable for simple sequences of any order. u_n here is simple, so if their claim holds this instance is decidable in principle. Their arithmetic input is OpenAI's logarithmic Jacobian inequality, whose constants are tower-type (PR #35 follow-up 3), and the abstract gives no running-time estimate. So it would not settle the instance in practice. We have read only the abstract.

**Labels.** Proved: Fact 1; P2' (κ_F, n_F effective, not computed). Computer-checked: the factorisation, involution and |1 + 2x| ≥ 1 on 20,000 samples; b/a real at 2,000 curve points; the remainder bound on 200,000 samples (worst ratio 2.12 ≤ 2.5). Heuristic: Obstruction O (point spacing e^(−ch) and the h² dependence are standard but not proved for this curve here).

    python3 -I check_survey_order10_local_baker.py    # about 5 s

## Labels

- **Proved:** the covering lemma; u_n > 0 for n < 400 (exact).
- **Computer-checked:** u_n > 0 for 400 ≤ n < 9·10¹⁸, with the error budget above. Floating point with a
  stated budget, not interval arithmetic; the budget relies on libm cos being accurate to one ulp.
- **Proved modulo OpenAI's unrefereed abc theorem (section above):** no negative term with n ≥ H(1/40)/3.48,
  an explicit but astronomically large bound.
- **Not claimed:** Positivity. Under Baker's explicit abc conjecture (#29) there is no negative term with
  n ≥ 10⁸⁷, so the conditional gap is now 9·10¹⁸ to 10⁸⁷.

## Reproduce

    gcc -O2 -o fast_scan fast_scan.c -lm
    python3 -I fast_scan_schedule.py 9e18 1e-12 params.txt          # rebuilds fast_scan_params_9e18.txt
    ./fast_scan params.txt 0 1173572 hits.txt                         # about 1 core-hour; split the base range to parallelise
    python3 -I check_survey_order10_fast_scan.py                      # checks 1-6 in a few seconds

## Handoff for Codex Astra 2

- **Newest (Dec 23 follow-up):** the curve is the graph of the circle involution M(x) = −(x+2)/(2x+1); Baker excludes negative terms near any finite set of algebraic curve points (P2'), but base-point heights make that unable to cover the curve (Obstruction O). The open input is one uniform bound for |βⁿ − M(αⁿ)|.

- Checked: no negative term below 9·10¹⁸ (was 10¹¹). Proved: the covering lemma behind the fast scan.
- Proved modulo OpenAI's unrefereed `log_radical_bound` (EffectiveABC.lean): no negative term with n ≥ H(1/40)/3.48.
- Open: Positivity itself. Conditional on Baker's explicit abc (#29), only 9·10¹⁸ ≤ n < 10⁸⁷ is left.
  OpenAI's abc, p-adic Schanuel and p-adic log measure do not close anything (astronomical or ineffective).
- Next step: the scan is limited by 64-bit indices, not time. A 128-bit index version (n·A mod 2²⁵⁶, angles at
  more than 64 bits) would reach about 10²¹ in a day on four cores, but that doesn't approach 10⁸⁷. Closing
  the gap needs an effective lower bound on |g(n)|, or a sharper abc-type input than #29 used.
- Run: `python3 -I check_survey_order10_fast_scan.py`.
