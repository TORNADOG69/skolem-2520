# The 23-adic trick as a general test: an inert-prime anchor criterion

2026-12-13. This turns the step that finishes the proof on main (the 23-adic step) into a general test. It then runs the test on order-six sequences that sit past the known decidability frontier. It is a constructed family, not an independently posed open problem, and it is not general Skolem.

## Setup

Let

    u(n) = a n + Σ_j ( c_j z_j^n + conj(c_j) conj(z_j)^n ) = a n + 2 Σ_j Re(c_j z_j^n),

with a a nonzero integer, z_j Gaussian integers, and coefficients c_j in Z[i] with conj(c_j)/c_j in {1, −1, i, −i}. These are the integer multiples of 1, i, 1+i and 1−i. Eq 13 on main is a = 1, c = (2, 4), z = (−4+7i, 8+i).

## Theorem (inert anchor). Proved.

Let p ≡ 3 mod 4 be prime with p ∤ a · Π N(c_j) N(z_j). Suppose r satisfies p | Re(c_j z_j^r) for every j. Then for every n ≥ 1 with n ≡ r mod (p+1),

    v_p(u(n)) = v_p(n).

In particular u(n) ≠ 0.

**Proof.** p is inert, so Z_p[i] is the unramified quadratic ring, and complex conjugation is its Frobenius σ. Put ρ_j = conj(z_j)/z_j. It is a unit of norm 1, so ρ_j = ω_j ⟨ρ_j⟩. Here ω_j is a (p+1)-th root of unity and ⟨ρ_j⟩ ≡ 1 mod p. Also κ_j = conj(c_j)/c_j is a 4th root of unity, and 4 | p+1. Then

    σ(c_j z_j^n) / (c_j z_j^n) = κ_j ω_j^n ⟨ρ_j⟩^n.

κ_j ω_j^n depends only on n mod (p+1). Roots of unity of order prime to p are distinct mod p. So the hypothesis p | Re(c_j z_j^r), which says κ_j ω_j^r ≡ −1 mod p, gives κ_j ω_j^n = −1 exactly for all n ≡ r. The binomial theorem gives ⟨ρ_j⟩^n ≡ 1 mod p^(v_p(n)+1). Hence

    c_j z_j^n + σ(c_j z_j^n) = c_j z_j^n (1 − ⟨ρ_j⟩^n) ≡ 0 mod p^(v_p(n)+1).

So the exponential part of u(n) has valuation above v_p(n) = v_p(a n), and v_p(u(n)) = v_p(n) < ∞. ∎

**Corollary (QNR anchor). Proved.** If every c_j is an integer and every N(z_j) is a quadratic nonresidue mod p, then r = (p+1)/2 works. The reason: z^((p+1)/2) squares to N(z) mod p, so it is purely imaginary mod p exactly when N(z) is a nonresidue. For Eq 13, N = 65 is a nonresidue mod 23, and the anchor class is n ≡ 12 mod 24, as on main.

**The coefficient condition is needed.** If conj(c)/c is not a root of unity, its 1-unit part never goes away, and the identity fails once p | n. The checker shows this for c = 4+i, the hard preset's coefficient: the identity fails in 60 of 90 tests. This is one more way to see why the 23-adic trick can't reach the preset (compare PR #10).

## Certificate

u is zero-free on n ≥ 0 if:

1. u(n) ≠ 0 for n < n0 (exact), and
2. for some such p and M = a closed multiple of p+1, every n ≥ n0 with u(n) ≡ 0 mod M lies in an anchor class mod p+1. This is a finite periodic check.

Bacik et al. Prop 53 / PR #6 say a congruence alone can never do it, because these sequences have zeros mod every modulus. The anchor is what closes the last class.

## What it settles

**Computer-checked.** The run covers root pairs z1, z2 with |z1| = |z2|, norm < 400, that are non-associate and non-conjugate. It keeps only pairs where every finite place has at least 3 distinct dominant roots, so it doesn't count cases already decidable by Bilu's criterion (arXiv 2501.16290); with 5 distinct roots and 4 archimedean dominant roots, the kept pairs sit past that frontier. That leaves 11 pairs, with norms 65 to 377. Coefficients c1, c2 range over ±1..±6, i·{1,2,3}, and (1±i)·{1,2,3}, with a = 1. That is 4,851 order-six sequences:

- 1,202 are proved zero-free by the certificate with an anchor prime p < 120. 278 of these have a non-real coefficient, which PR #6 does not cover.
- 366 have a zero below 64.
- 3,283 are not settled with p < 120. Some may need a larger p. Some (like the hard preset) can't be settled this way at all. **Guess:** most of these have a profinite zero outside every anchor class.

The anchor primes used most often are 7 (298 cases), 11 (216), 3 (192), 31 (150) and 23 (106).

Simplest example, p = 3: u(n) = n − 4Re((−8+i)^n) − 2Re((−7+4i)^n) (terms −6, 47, −316, 1969, …). Mod 4, every zero n ≥ 64 is ≡ 2 mod 4, and on that class v_3(u(n)) = v_3(n). Together with a direct check of n < 64, that is the whole proof.

These sequences are constructed, so "open" only means past the known general decision criteria, not posed in the literature. None is a shift or rescaling of Eq 13 or a PR #6 member: PR #6 has integer coefficients 2, 4 and norms 5(a²+4), and for example norm 85 isn't of that form.

**Side remark on PR #6 (checked).** For t = 1 and t = 3 in PR #6's family, some place above 5 has only 2 dominant roots, so those members are already inside the known-decidable region. t = 0, 2, 4, 5 are past it. PR #6's own claims are unaffected; it says "four equally dominant roots", which is the archimedean count.

## Break attempts (all in the checker)

- No zero n ≤ 200 for any certified sequence, by exact arithmetic.
- v_p(u(n)) = v_p(n) in 8,000 random anchor-class tests with v_p(n) up to 5.
- The zero classes are unchanged when the scan starts at n0 = 300 instead of 64.
- Control: a non-anchor class has the expected density of multiples of p.

## Reproduce

    python3 -I check_skolem_inert_anchor_family.py

This is pure Python and takes about 35 s.

## Handoff for Codex Astra 2

- **Proved:** the inert-anchor theorem and the QNR corollary above. With the finite certificate, they prove 1,202 constructed order-six sequences past the decidability frontier are zero-free, 278 of them with non-real coefficients.
- **Checked:** every count above, by the checker. Also that PR #6's t = 1, 3 are inside the known-decidable region.
- **Open:** a clean "iff". When the eventual zero class is unique (PR #6 setting), the certificate exists exactly when that class lies in an anchor class for some inert p. Unknown: whether that can be decided without a search over p, and how often it fails as p → ∞.
- **Next step:** for the 3,283 unsettled cases, compute the unique eventual class mod closure(p+1) for inert p up to 10^4. Record which get an anchor. For those that never do, check whether a rational twisted zero exists (PR 9's method). That would show whether the inert anchor and rational twists together cover everything the local method can do.
- **Not for the hard preset:** its coefficient 4+i breaks the hypothesis (check 6). Its status is in PR #13.
