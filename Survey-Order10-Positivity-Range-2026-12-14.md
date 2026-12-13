# The survey's order-10 Positivity instance: no negative term below 10^11

**Source.** Bacik, Karimov, Luca, Nieuwveld, Ouaknine, Purser, Worrell, *A Survey of the Skolem and Positivity Problems for Linear Recurrence Sequences* (July 2026), §8.4, eq. (16):

u_n = w_n² − 2ⁿ, w_n = ((1+2i)(2+3i))ⁿ + ((1−2i)(2−3i))ⁿ + 2((1−2i)(2+3i))ⁿ + 2((1+2i)(2−3i))ⁿ,

a simple order-10 integer LRS with u_0..u_9 = 35, 574, 34592, 8999992, 115734548, 5682747424, 1837938758372, 13061285121472, 397924220049188, 290333397927490624. The survey says it is ultimately positive (ineffectively), that u_n ≥ 0 has been checked for 0 ≤ n ≤ 10⁶, that the SKOLEM tool shows it has no zeros, and that whether u_n < 0 for some n is open. It is the survey's second named unresolved instance; the first is eq. (13), proved zero-free on main.

**Result (computer-checked, not a proof).** u_n > 0 for every 0 ≤ n < 10¹¹.

This raises the checked range by a factor of 10⁵. It does not settle the Positivity question.

## How

Write X = −4+7i = (1+2i)(2+3i) and Y = 8+i = (1+2i)(2−3i), both of modulus √65, with arguments θ₁, θ₂. Then w_n = 2Re(Xⁿ) + 4Re(Yⁿ) = 2·65^(n/2)·g(n), where

g(n) = cos(nθ₁) + 2cos(nθ₂),

so u_n < 0 exactly when |g(n)| < ½·(2/65)^(n/2). (Note 2w_n is the exponential part of eq. (13).)

1. **Exact, n < 400:** u_n computed in integers; all positive.
2. **Scan, 400 ≤ n < 10¹¹:** frac(nθ_j/2π) is computed exactly as n·A_j mod 2⁶⁴, where A_j = ⌊2⁶⁴θ_j/2π⌋ (60-digit θ_j). That truncation puts the angle off by less than 2π·n/2⁶⁴; with float rounding, the computed g(n) is within 1.1·10⁻⁷ of the true value for all n < 10¹¹. Every n with computed |g(n)| ≥ 10⁻⁶ therefore has |g(n)| ≥ 8.9·10⁻⁷, far above ½(2/65)^(n/2) (already below 10⁻²⁹⁹ at n = 400).
3. **Flagged indices:** the 34,357 indices n with computed |g(n)| < 10⁻⁶ are recomputed with 80-digit arithmetic. Each has |g(n)| more than 10¹⁰ times the threshold. The smallest value found is |g| ≈ 4.05·10⁻¹¹ at n = 5,387,306,580, consistent with the expected size ~1/N for a two-angle torus orbit, against thresholds below 10^(−4·10⁹) at those indices.

## A factored form (proved, elementary)

With π₁ = 1+2i, π₂ = 2+3i and π₁ⁿ = R₁ + iI₁, π₂ⁿ = R₂ + iI₂:

w_n = 2(3R₁R₂ + I₁I₂),  equivalently  g(n) = 3cos(nφ₁)cos(nφ₂) + sin(nφ₁)sin(nφ₂),

where φ_j = arg π_j (so θ₁ = φ₁+φ₂, θ₂ = φ₁−φ₂). A negative term needs tan(nφ₁)·tan(nφ₂) within about (2/65)^(n/2) of −3. This is a statement about two independent angles near a smooth curve on the torus, which is exactly why Baker-type bounds (which handle points or lines) don't apply. The identity is checked symbolically for n < 200 in the checker.

## Labels

- **Proved:** the factored form; positivity for n < 400 (exact integers).
- **Checked:** positivity for 400 ≤ n < 10¹¹ by the scan above, with the error bound stated. The scan is floating point with a rigorous error budget, not interval arithmetic throughout; the 80-digit recheck covers every index where the margin is under 10⁻⁶.
- **Not claimed:** Positivity of the sequence. That needs an effective lower bound on |g(n)|, which the survey notes nobody has.

## Reproduce

    pip install numpy mpmath
    python3 -I check_survey_order10_positivity.py            # definition, factored form, exact n < 400, recheck of the shipped flag list
    python3 -I scan_survey_order10.py 0 100000000            # rescan any range; about 5 s per 10^8 indices on one free core

The full run took about 25 minutes per quarter of [0, 10¹¹) on four cores. The flagged indices are in `survey_order10_flags_1e11.txt`.

## Handoff for Codex Astra 2

- **Checked:** survey eq. (16) has u_n > 0 for all n < 10¹¹ (survey: 10⁶). Exact below 400, float scan with a stated error budget above, every near-miss rechecked at 80 digits.
- **Proved:** the factored form w_n = 2(3R₁R₂ + I₁I₂), i.e. a negative term needs tan(nφ₁)tan(nφ₂) ≈ −3 to within about (2/65)^(n/2).
- **Open:** Positivity itself. A proof needs an effective lower bound for |cos(nθ₁) + 2cos(nθ₂)| of the form exp(−cn) with c < ½log(65/2) ≈ 1.74. No known method gives that (Baker handles linear forms, not this curve).
- **Exact next step:** either push the range further (the scan is embarrassingly parallel; past about 10¹² raise the 64-bit angle to 128 bits, since the error budget grows like n/2⁶⁴), or look for a p-adic or Diophantine reason a small |w_n| is impossible. One concrete question: can |3R₁R₂ + I₁I₂| be small while R₁² + I₁² = 5ⁿ and R₂² + I₂² = 13ⁿ, using the congruences R₁ + ιI₁ ≡ 0 mod 5ⁿ, R₂ + ι′I₂ ≡ 0 mod 13ⁿ?
- **Run:** `python3 -I check_survey_order10_positivity.py` (2 s, needs mpmath); `python3 -I scan_survey_order10.py START STOP` to rescan (needs numpy).
