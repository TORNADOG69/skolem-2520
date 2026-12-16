# OpenAI's Dec 14 p-adic jet height inequalities don't reach the Hard preset or order-10 Positivity

2026-12-16. Stacked on PR #31. The user asked whether the methods in OpenAI's new math release can be used here.
Checked: "Beal's conjecture and primes of order three", "The Erdős–Mollin–Walsh conjecture and gaps in powerful
progressions" and "Absolute spectral height inequalities on the projective line" (all Dec 14, 2026), plus
"Euclidean geometry in the asymptotic spectrum of tensors" (Nov 24, 2026), at github.com/openai/math commit
d8a83e9. All unrefereed. Their statements are taken as claims.

**Answer: no.** The jet machinery is real, explicit and effective, but it rewards only *finite-place* proximity
(high prime multiplicities, p-adic closeness to rational targets). Both of our problems are decided at the
archimedean place, and our points have almost all of their height in simple or double primes.

## What the jet idea is

For an algebraic number t in C_p, the paper compares its algebraic lift with the Teichmüller (multiplicative)
lift ⟨t⟩ in Fontaine's A_inf, divides the difference by ξ = p − ⟨p⟩ and calls the result ∂t. If t = p^m u at an
unramified place, ∂t = m p^(m−1) u + p^m ∂u, so the "second layer" d = ν(∂t) is (m − 1) log p (or m log p when
p | m). A simple zero has d = 0; a double zero has d = log p. Frequency windows z and pz share an input through
Frobenius, which lets the inequalities give weight to multiplicity two and up.

## 1. The two-layer inequality is automatic on the unit circle (proved)

Theorem 1.1 of the height paper: for nonrational algebraic x,

    Σ_v n_v b_2(c_v, d_v) < 2 h_2(x) − 0.8588,   b_2(c, d) = d − (√(2d₊) − √(2c − d))₊²,

with c_v = |ν_v(x)| at finite places. For 0 ≤ d ≤ c one has b_2(c, d) ≤ (2√2 − 2) c, with equality at d = c
(and b_2 = d < 0 when d < 0). If |τx| = 1 at every complex embedding, the product formula gives
Σ_v n_v c_v = 2 h_2(x) − log 2, so the left side is at most (2√2 − 2)(2h_2 − log 2), which is below the right
side as soon as h_2(x) > 0.83. So the theorem holds automatically for such x and can't rule anything out.

The natural points for both problems are of this kind. Hard preset: x = W/W̄ with W = v^n D (#27). A zero
means n + W + W̄ = 0, i.e. x is archimedean-close to −1, which this inequality doesn't see. Order-10: x = V/V̄
with V = (2+3i)^n E (#29), and a negative term means Re V is small, again archimedean. Both have |x| = 1, and
h_2 > (n/2) log 13 from the 13-adic part.

## 2. The Beal-paper master inequality loses by a factor of about 4 (estimate)

The 3-term route (#27, #29) gives a coprime triple a + b = c with a tiny, b a square, and c = 13^n·m/d² with
m = N(D) or N(E) about 5^n. The Beal paper's height argument (its theorem on primes of order three) needs gains above H/6 on the cover D. Using the paper's
own rates: the 13^n part gains .146745 per unit of order, about 0.376 n in total. The target is H/6 ≈ 0.696 n,
and primes of order one or two (all of m, and every prime of b) cost about .235 log p each, about 0.869 n
more. The gain is short by a factor of about 4.2. It works in Beal's setting because there almost all the
height sits in primes of order 3 or more.

## 3. The tensor paper (Nov 24)

It sets up "spectral prices" for tensors (a shared bit costs a Euclidean distance; mean widths of convex hulls).
Its applications are matrix multiplication lower bounds and sunflowers. It enters the Dec 14 papers only as
the foundation of the product formula. Nothing in it touches linear recurrences directly.

## Why this is structural (argument, not a theorem)

A zero of the Hard preset changes the finite-place data of any point built from W, W̄ and n only through the
primes of n, worth O(log n) against a height of order n. The same holds for a negative term of the order-10
sequence. Finite-place height inequalities therefore can't separate a zero (or a negative term) from a
non-zero, however sharp their constants. An archimedean analogue (effective Roth, or a lower bound for
|Re W| of the right shape) is still what's missing. The height paper itself frames its result as approximation
"at several finite places".

## Labels

- **Proved:** the bound b_2 ≤ (2√2 − 2)c and that Theorem 1.1 is automatic for |x| = 1, h_2 > 0.83 (section 1).
- **Computer-checked:** the |x| = 1 and 13-adic height facts for even n ≤ 200; the numbers in section 2.
- **Estimate:** section 2 uses the Beal paper's stated rates and losses; it's a budget, not a proof.
- **Argument (not formalised):** the "structural" paragraph.
- **External, unrefereed:** every OpenAI statement quoted here.

## Reproduce

    python3 -I check_skolem_openai_jets_obstruction.py

## Handoff for Codex Astra 2

- Checked and recorded: OpenAI's Dec 14 jet and height inequalities and the Nov 24 tensor paper give nothing for
  the Hard preset or the order-10 instance. Section 1 is a short proof of why.
- Open: same as #31. Both instances need an archimedean effective bound (lower bound for |Re W| or |g(n)|).
- Next step: if OpenAI ever states an archimedean version (effective Roth or an effective subspace theorem with
  explicit constants), re-run the #27/#29 template with it. Otherwise there's no new route here.
- Run: `python3 -I check_skolem_openai_jets_obstruction.py`.
