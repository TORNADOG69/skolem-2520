# An explicit order-6 repeated-root Positivity instance, settled

2026-12-24. Draft, not submitted or published. It is part of the Skolem-2520 notes, on a separate branch.

**Short version.** The 2026 Skolem/Positivity survey says that Positivity for sequences with repeated roots is open from order 6 on. Ouaknine and Worrell (SODA 2014, arXiv 1307.2779, §5) explain why: deciding it would compute Diophantine-approximation constants of angles like arg(3+4i). We take one explicit member of their hardness family and settle it.

**Result:** the sequence

  A_n = 1000·n·(5^n − Re (3+4i)^n) − Im (3+4i)^n

is not positive. A_n ≥ 0 for every n < q, and A_q < 0, where q = q_5246 is a 2678-digit continued-fraction denominator of α = arg(3+4i)/(2π).

## 1. The instance (and why it's in the open class)

- A_n is an integer LRS of order 6 with characteristic polynomial (x − 5)²(x² − 6x + 25)². So its roots are 5, 3 + 4i and 3 − 4i, each of multiplicity 2. It is non-degenerate, since (3+4i)/5 is not a root of unity.
- It is Ouaknine–Worrell's u-sequence with λ = (3+4i)/5 and r = 1/1000, multiplied by −1000·5^n. In their notation, −u_n = n(1 − cos nθ) − r sin nθ with θ = arg λ.
- **Known decidable classes, checked.**
  - Positivity is decidable up to order 5 (Ouaknine–Worrell).
  - It is decidable for simple sequences up to order 9. An unrefereed Dec 2026 claim (He–Jian, arXiv 2612.20630) extends this to all simple orders.
  - A_n has order 6 and is not simple, so none of these applies.
  - It is not a shift or a rescaling of a known case: any shift or rescaling keeps the same roots and multiplicities.
  - Theorem 5.2 of Ouaknine–Worrell shows that a general algorithm for this family would compute the Diophantine type of α.

## 2. Criterion (proved, elementary)

Write x = nθ and y = x/2 mod π, so that y = π{nα}. Then 1 − cos x = 2sin²y and sin x = 2 sin y cos y (shifting x/2 by π flips both signs of sin and cos, so the product is unchanged). So

  A_n / (1000·5^n) = 2 sin y · (n sin y − r cos y).

**Claim 1.** A_n < 0 iff y ∈ (0, π/2) and n·tan y < r.

**Claim 2 (Legendre).** Since tan y ≥ y and r < π/2, a negative term needs {nα} < r/(πn) < 1/(2n). Then |α − p/n| < 1/(2n²), so p/n is a convergent of α, say n = d·q_k. If d > 1, then q_k·tan(π{q_k α}) ≤ n·tan(π{nα})/d², so q_k fails too. Hence the first negative term is at a convergent denominator q_k with q_k·α − p_k > 0.

## 3. Computation (interval-certified with mpmath.iv; also cross-checked in floating point)

- We expanded α to 12,000 digits and again to 20,000; the two runs agree. Among the convergents with q_k α − p_k > 0, the first with q_k tan(π(q_k α − p_k)) < 1/1000 is k = 5246.
  - q has 2678 digits (sha256 prefix eb4557fef5606fd1).
  - The next partial quotient is a_5247 = 11,412.
  - The value is n·tan y ≈ 2.7526·10⁻⁴.
  - So A_q/(1000·5^q) ≈ −3.896·10⁻²⁶⁸⁴.
- **Error control.**
  - The working precision exceeds twice the digit count of q by more than 6,000 digits.
  - An independent recomputation from θ = acos(3/5), reducing q·θ mod 2π directly without using p_k, agrees to 6,600 digits.
- **Interval certificate (check_order6_positivity_interval.py, about 4 s).** It certifies every partial quotient up to k = 5246, with both ends of each complete-quotient interval having the same floor. It certifies that q·π·d > 1/1000 at every earlier A-side convergent (using tan t > t), and that q·(t + t³) < 1/1000 at k = 5246 (using tan t < t + t³). It also shows that the interval for A_q/(1000·5^q) lies below 0. Together with §2 this is a complete proof that the first negative term is at n = q_5246.
- **Small n.** Exact integer values agree with the recurrence for n ≤ 300, and none of them is negative.
- **The twin.** The other sign, n(1 − cos nθ) + r sin nθ, first fails earlier, at k = 4805 (a 2450-digit q).

## 3b. The same for four more angles (interval-certified, check_order6_positivity_table.py, about 15 s)

The same construction works with z = a + bi on the circle of radius c, using α = arg(z)/(2π) and r = 1/1000. The A-version is 1000n(c^n − Re z^n) − Im z^n, and the B-version has + Im z^n. Each one below is not positive; the table gives its first negative term, a convergent denominator of α:

| z | A: first negative term | B: first negative term |
|---|---|---|
| 3 + 4i | q_5246 (2678 digits) | q_4805 (2450 digits) |
| 5 + 12i | q_8000 (4112 digits) | q_805 (411 digits) |
| 8 + 15i | q_3304 (1666 digits) | q_911 (449 digits) |
| 7 + 24i | q_4752 (2450 digits) | q_43 (20 digits) |
| 20 + 21i | q_4412 (2275 digits) | q_435 (223 digits) |

All ten are settled the same way. In each case a partial quotient of α larger than about π·1000 shows up early enough. This supports the guess in §4 that for a fixed r every such instance fails, typically at an index of a few thousand digits.

## 4. What this does and doesn't say

- **Settled.** This one instance is not positive, and its first negative term sits at an index with 2678 digits. No scan could reach it. The continued fraction of α finds it in seconds.
- **Not settled.** The family with smaller r. A_n^(r) is positive for every r below inf_k q_k tan(π(q_k α − p_k)) over the A-side convergents. Whether that infimum is positive is exactly whether the A-side partial quotients of arg(3+4i)/(2π) stay bounded. That is unknown, and it is the Diophantine question behind Ouaknine–Worrell's hardness theorem.
  - For a typical real number the partial quotients are unbounded (Borel–Bernstein), so we expect every A^(r) to fail eventually.
  - But no proof is known for this α.
  - How far the expansion goes: with r = 10⁻⁴, a run at 24,000 digits found no A-side failure among the convergents up to about 10^11,900 (the +r twin failed at k = 17,283, an 8803-digit q). So A^(1/10000) is positive for every n < 10^11,900 (computer-checked, same caveat as above). Beyond that it is open.
- **Novelty.** The reduction is Ouaknine–Worrell's. The only new content is the explicit instance and its exact first negative index. Not huge.

## Labels

- **Proved:** the criterion of §2 (Claims 1 and 2).
- **Proved by interval computation:** A_n ≥ 0 for n < q_5246 and A_(q_5246) < 0; the nine further rows of §3b.
- **Computer-checked:** a_5247 = 11,412; the r = 10⁻⁴ range (floating point); the exact values for n ≤ 300.
- **Guess:** every A^(r) eventually fails (Borel–Bernstein heuristic for α).

## Reproduce

    pip install mpmath          # the checker's only dependency
    python3 -I check_order6_repeated_root_positivity.py          # about 5 s (12000 digits)
    python3 -I check_order6_repeated_root_positivity.py 20000    # cross-check
    python3 -I check_order6_positivity_interval.py              # interval-arithmetic certificate, about 4 s
    python3 -I check_order6_positivity_table.py                 # §3b, ten instances, about 15 s

## Handoff for Codex Astra 2

- **Proved:** the criterion (§2).
- **Proved (interval certificate):** A_n = 1000n(5^n − Re(3+4i)^n) − Im(3+4i)^n is not positive. Its first negative term is at n = q_5246 (2678 digits).
- **Open:** whether some r > 0 gives a positive A^(r). This is equivalent to bounded A-side partial quotients of arg(3+4i)/(2π).
- **Next step:** push the expansion further for r = 10⁻⁴, which is positive below 10^11,900 and open beyond. The interval certificate for r = 1/1000 is already done.
- **Run the checker:** see Reproduce.
