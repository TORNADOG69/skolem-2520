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

- Checked: no negative term below 9·10¹⁸ (was 10¹¹). Proved: the covering lemma behind the fast scan.
- Proved modulo OpenAI's unrefereed `log_radical_bound` (EffectiveABC.lean): no negative term with n ≥ H(1/40)/3.48.
- Open: Positivity itself. Conditional on Baker's explicit abc (#29), only 9·10¹⁸ ≤ n < 10⁸⁷ is left.
  OpenAI's abc, p-adic Schanuel and p-adic log measure do not close anything (astronomical or ineffective).
- Next step: the scan is limited by 64-bit indices, not time. A 128-bit index version (n·A mod 2²⁵⁶, angles at
  more than 64 bits) would reach about 10²¹ in a day on four cores, but that doesn't approach 10⁸⁷. Closing
  the gap needs an effective lower bound on |g(n)|, or a sharper abc-type input than #29 used.
- Run: `python3 -I check_survey_order10_fast_scan.py`.
