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

## 5. The criterion as a theorem (Dec 24)

**Setting.** z = a + bi is primitive (gcd(a, b) = 1, ab ≠ 0) with c = |z| an integer, θ = arg z, and α = θ/(2π), which is irrational (Niven). For r > 0 put

  A_n(r) = n(c^n − Re z^n) − r·Im z^n  and  B_n(r) = n(c^n − Re z^n) + r·Im z^n.

For rational r = s/R, R·A_n is an integer LRS of order 6 with roots c, z, z̄, each of multiplicity 2. Write {x} for the fractional part, and let p_k/q_k be the convergents of α, with complete quotients α_(k+1) = [a_(k+1); a_(k+2), …].

**Theorem P (proved).**
- (a) A_n(r) < 0 iff 0 < {nα} < 1/2 and n·tan(π{nα}) < r. B_n(r) < 0 iff 1/2 < {nα} < 1 and n·tan(π(1 − {nα})) < r.
- (b) **Positivity.** A(r) is positive (all terms ≥ 0) iff r ≤ R₊(α), where R₊(α) = inf over n ≥ 1 with 0 < {nα} < 1/2 of n·tan(π{nα}). For B, the same holds with R₋(α), the infimum over n with 1/2 < {nα} < 1.
  - When r < π/2, only convergents matter: the first failure, if any, is at a q_k with q_kα − p_k > 0, which happens iff k is even. So A(r) is positive iff q_k·tan(π(q_kα − p_k)) ≥ r for every even k.
  - The B version uses odd k.
- (c) **Ultimate Positivity.** Let L₊(α) = liminf over even k of q_k(q_kα − p_k) = liminf over even k of 1/(α_(k+1) + q_(k−1)/q_k). Then A(r) is ultimately positive if r < π·L₊(α), and not ultimately positive if r > π·L₊(α). The same holds for B with L₋ (odd k).
- (d) So some r > 0 makes A positive, or ultimately positive, iff the partial quotients a_(k+1) with k even are bounded. Here α is "one-sided badly approximable". The same holds for B with odd k.

*Proof.*
- (a) is §2: A_n/c^n = 2 sin y (n sin y − r cos y) with y = π{nα}.
- (b) For r < π/2, the Legendre step of §2 applies, and q_kα − p_k = (−1)^k/(q_kα_(k+1) + q_(k−1)).
- (c) If n·tan(π{nα}) stays bounded along a sequence, then {nα} → 0 there, and n·tan(π{nα}) = π·n{nα}·(1 + O({nα}²)). The values n{nα} < 1/2 occur only at convergents (Legendre), and q_k|q_kα − p_k| = 1/(α_(k+1) + q_(k−1)/q_k).
- (d) follows from 1/(a_(k+1) + 2) < q_k|q_kα − p_k| < 1/a_(k+1). ∎

**What is known.** Ouaknine and Worrell (SODA 2014, §5) use exactly these sequences. Their Theorems 5.1 and 5.2 show that deciding Ultimate Positivity, or Positivity, at order 6 would compute the two-sided constants L∞(t) and L(t) of t = α, and their proof contains the dichotomy behind (b) and (c). So **the criterion is essentially theirs**. What we add:
- the one-sided split, A ↔ even k and B ↔ odd k;
- the exact finite-n form through convergents and tan, rather than only the asymptotic constant;
- (d) stated as one-sided bad approximability.

All of these are routine. Our own content in this PR is the explicitly certified instances of §3 and §3b, and §6 below.

## 6. Zeros of the same family (Skolem side): a uniform bound (proved; check_order6_theorems.py, section 1)

**Theorem Z.** Let z be primitive with c = |z| an integer, r = s/R a positive rational, and P a prime of Z[i] dividing z, lying over p. If A_n(r) = 0 or B_n(r) = 0 with n ≥ 1, then

  n·v_P(z) ≤ 2·log_p(R²n² + s²).

So zeros can occur only at a few small n, which a direct check settles. For r = 1/1000 and the five angles of §3b, the bound gives n ≤ 25, and no zero with n ≥ 1 exists (checked exactly up to n = 300).

*Proof.* As in §2, A_n = 0 iff sin(nθ/2) = 0 or tan(nθ/2) = s/(Rn). The first is impossible, because z/c is not a root of unity. The second is equivalent to e^(inθ) = (Rn + is)/(Rn − is). Since e^(iθ) = z/c and (z/c)² = z/z̄, squaring gives

  (z/z̄)^n = ((Rn + is)/(Rn − is))².

Because z is primitive, P does not divide z̄, so the left side has P-valuation n·v_P(z) ≥ n. On the right, the valuation is at most 2·v_P(Rn + is) ≤ 2·log_p N(Rn + is) = 2·log_p(R²n² + s²). For B, replace s by −s. ∎

- The bound is sharp in kind: zeros do occur for special r. For z = 3 + 4i, r = 1/2 gives A_1 = 0, and r = 8/3 gives A_2 = 0, since r = n·tan(nθ/2) is rational.
- On 400 random (z, s, R), all 164 zeros found with n ≤ 200 satisfy the bound.
- It is elementary. We have not seen it stated, and it may well be folklore. It settles the Skolem problem for the whole two-parameter family at once, with no scan.

## 7. Map of the order-6 repeated-root case (proved where marked; the classification is a sketch)

Normalize by the dominant modulus ρ. For Positivity a dominant real positive root is needed, and its multiplicity must be the largest among the dominant roots, since otherwise an oscillating term of top degree changes sign infinitely often.

**Order 6, dominant roots with a repetition.**
- **Real double + complex pair double (2 + 4).** Here u_n/ρ^n = n(A + 2Re(βe^(inθ))) + B + 2Re(γe^(inθ)).
  - If A < 2|β|, u is not positive.
  - If A > 2|β|, u is eventually positive, and a finite check settles it.
  - If A = 2|β|, the n-part is 2|β|n(1 + cos(nθ + φ)) with φ = arg β, so the problem is approximating the single point (π − φ)/(2π) by nα mod 1.
    - When φ − π is an integer multiple of θ (for example β a real multiple of a power of z), this is the homogeneous family of §5 after an index shift.
    - Otherwise it is the inhomogeneous version for the same single angle. Our §5 does not cover that case; Ouaknine–Worrell's hardness uses the homogeneous one.
- **Real double + two simple pairs, or real triple + one pair.** The n-term (or n²-term) dominates bounded oscillation, so u is eventually positive, effectively. Decidable.
- **Complex pair triple (no real dominant root), or pair double + pair simple with no real root.** The top-degree oscillation changes sign. Not positive.
- **Roots ρ and −ρ both dominant.** Split into even and odd subsequences of lower order.

So **at order 6 every repeated-dominant configuration either is decided by size or reduces to approximating a single angle, homogeneously (§5) or inhomogeneously**. No order-6 configuration needs two angles. The non-dominant repeated cases (dominant roots simple, repeated roots smaller) we did not classify; we expect, but have not checked, that they follow the simple-root methods.

**The first two-angle configuration is at order 8**, and its naive version is decided.

**Proposition D (proved; checker section 3).** Let z1 = 16 + 63i and z2 = 33 + 56i (norm 65², with multiplicatively independent angles), let t > 0, and put U_n = n(65^n − Re z1^n) − t·Re z2^n. This is order 8, with roots 65, z1 and z̄1 double and z2 and z̄2 simple. U is not even ultimately positive.

*Proof.*
- For each large convergent q_k of α1, Dirichlet gives m ≤ 6 with ‖m q_k α2‖ ≤ 1/7.
- Put n = m·q_k. Then n(1 − cos nθ1) ≤ 2π²m³/q_k, while t·cos(nθ2) ≥ t·cos(2π/7) > 0.6t.
- So U_n < 0 once q_k > 2π²·216/(0.6t). ∎

The same argument works for any irrational α1 and any α2. So a genuinely hard multi-angle instance needs the second-angle term to vanish where the first angle nearly cancels, and that requires product roots such as z1z2/ρ, which means higher order. That is the precise obstruction, and it is where an open multi-angle Positivity case would have to live.

## 8. The inhomogeneous single-angle case: an explicit instance (Dec 24)

§7 left one order-6 subcase that §5 does not cover: the n-part has a phase β whose angle is not π plus a multiple of θ. Here is an explicit integer instance.

- **Instance.** z = 3+4i = (2+i)², β = 5+12i = (3+2i)², R a positive integer,
  V_n = R·n·(13·5^n + Re(β z^n)) − Im(β z^n), for n ≥ 1.
  - Characteristic roots 5 (double), z and z̄ (double each): order 6, every dominant root repeated.
  - V_0 = −12, so we ask Positivity from n = 1 on (the shift W_m = V_{m+1} is an LRS of the same order).
- **Why it is inhomogeneous (proved).** Write α = θ/2π and c the fractional part of (π − φ)/2π, with φ = arg β. If c were in Zα + Q, some power (−β/13)^m would equal a root of unity times (z/5)^k. Unique factorization in Z[i] rules that out: the left side has 3+2i in it, the right side only 2+i and 2−i. So this is not a shift, rescaling or subsequence of the homogeneous family in §5.
- **Criterion (proved, same computation as §2).** With y = π(nα − c),
  V_n/(13·5^n) = 2 sin y · (n sin y + cos y / R).
  So V_n < 0 exactly when nα − c lies just below an integer, at distance δ with n·tan(πδ) < 1/R.
- **Zeros (proved, Theorem Z method).** sin y = 0 would mean β z^n = −13·5^n, impossible at the prime 3+2i (valuation 2 on the left, 1 on the right). Otherwise e^{2iy} = (Rn − i)/(Rn + i), and comparing valuations at 2+i gives n ≤ 2 log_5(R²n² + 1). For R = 10 and R = 1000 that means n ≤ 11 and n ≤ 25, and a direct exact check finds no zero for 0 ≤ n ≤ 80.
- **Not positive (computer-checked).** We use Ostrowski's inhomogeneous expansion of c along the convergents of α to find a term that meets the criterion.
  - R = 10: V_N < 0 at N = 1,335,069. Checked exactly in integers; |V_N| has 3,099,914 bits.
  - R = 1000: V_N < 0 at an index N with 280 digits (stored in order6_inhom_witness_R1000.txt). Interval-certified with mpmath.iv: V_N/(13·5^N) ≈ −1.308·10⁻²⁸⁶.
  - These are witnesses, not claimed to be the first negative terms.
- **What it means.** The inhomogeneous order-6 case is no safer than the homogeneous one: small r still gives non-positive sequences, with first failures controlled by an inhomogeneous approximation constant of α at c. Deciding Positivity here for every r needs those constants, which nobody knows how to compute. So this subcase is at least as hard as §5. Our part is the explicit instance, the independence argument, the zero bound and the certified witnesses; the criterion is the routine adaptation of §2.
- Checker: check_order6_inhomogeneous.py (about a minute, ALL PASS).

## 9. Two angles that Dirichlet doesn't kill: an order-10 instance (Dec 24)

Proposition D shows that putting the second angle only in a simple term fails: Dirichlet makes the sequence negative. The other way is to put both angles in the n-part.

- **Instance.** z1 = 16+63i = i(8−i)², z2 = 33+56i = −(4−7i)², both of modulus 65,
  W_n = n·(2·65^n − Re z1^n − Re z2^n) − Im z1^n, for n ≥ 1 (W_0 = 0).
  - Characteristic roots 65, z1, z̄1, z2, z̄2, each double: order 10, every dominant root repeated.
  - With a = arg(2+i) and b = arg(3+2i), arg z1 = π/2 + 2(a − b) and arg z2 = π − 2(a + b). Unique factorization in Z[i] makes a, b and π linearly independent over Q, so α1 = arg z1/2π, α2 = arg z2/2π and 1 are independent. That rules out any reduction to one angle or to a shift of §5 or §8.
- **Lemma (proved).** W_n ≤ 0 implies n·max(‖nα1‖, ‖nα2‖) ≤ π/4.
  - Proof: W_n/65^n = n(1 − cos x1) + n(1 − cos x2) − sin x1 with x_i = 2πnα_i. Use 1 − cos x_i ≥ 8‖nα_i‖² and |sin x1| ≤ 2π‖nα1‖. Then W_n ≤ 0 gives 8n‖nα1‖² ≤ 2π‖nα1‖, so n‖nα1‖ ≤ π/4, and 8n‖nα2‖² ≤ 2π‖nα1‖ ≤ π²/(2n), so n‖nα2‖ ≤ π/4.
  - So positivity of W is a question about simultaneous approximation of (α1, α2) at the scale c/n. Dirichlet only gives n^(−1/2), which is why Proposition D's trick does not apply.
- **Computation (proved by exact enumeration, check_order10_two_angle_positivity.py, about 15 s).**
  - In each dyadic range [M, 2M), every n with n·max‖nα_i‖ ≤ π/4 gives a point of the lattice spanned by (4, ⌊Kα1⌋, ⌊Kα2⌋), (0, K, 0), (0, 0, K), with K = 8M², in the box |c0| < 8M, |c1|, |c2| < 9M.
  - The script LLL-reduces the basis, bounds the coefficients exactly with the rational inverse, and lists every lattice point in the box. A test against brute force on n < 2^17 (with the looser constant 20) found the same 75 values of n.
  - Result: the only n below 2^665 (about 10^200) that meets the lemma's condition is n = 1, and W_1/65 ≈ 0.277 > 0. So **W_n > 0 for every 1 ≤ n < 2^665**, and W has no zero there either (a zero also meets the condition).
  - Extended in chunks (`python3 check_order10_two_angle_positivity.py J J0`, logs in order10_runs/): no lattice point at all in any box for 2^665 ≤ n < 2^3322. So **W_n > 0 for every 1 ≤ n < 2^3322 (about 10^1000)**. We stop the computation there.
- **Guess.** W is positive for all n ≥ 1.
  - Evidence: for almost every pair (α1, α2), only finitely many n have n·max‖nα_i‖ ≤ π/4 (Borel–Cantelli, since Σ 1/n² converges), and our pair has none past n = 1 up to 10^1000.
  - What a proof needs: a lower bound n·max(‖nα1‖, ‖nα2‖) > π/4 for all n > 1, for arguments of Gaussian integers. Baker's method only gives each ‖nα_i‖ ≥ n^(−C) with a huge C, nowhere near c/n. So we know of no method that settles it, and we haven't seen this instance in the literature.
- **Labels.** The lemma is elementary and its shape is standard. The instance, the independence argument and the certified range are ours.

## 4. What this does and doesn't say

- **Settled.** This one instance is not positive, and its first negative term sits at an index with 2678 digits. No scan could reach it. The continued fraction of α finds it in seconds.
- **Not settled.** The family with smaller r. A_n^(r) is positive for every r below inf_k q_k tan(π(q_k α − p_k)) over the A-side convergents. Whether that infimum is positive is exactly whether the A-side partial quotients of arg(3+4i)/(2π) stay bounded. That is unknown, and it is the Diophantine question behind Ouaknine–Worrell's hardness theorem.
  - For a typical real number the partial quotients are unbounded (Borel–Bernstein), so we expect every A^(r) to fail eventually.
  - But no proof is known for this α.
  - How far the expansion goes: with r = 10⁻⁴, a run at 24,000 digits found no A-side failure among the convergents up to about 10^11,900 (the +r twin failed at k = 17,283, an 8803-digit q). So A^(1/10000) is positive for every n < 10^11,900. A second run at 60,000 digits found no A-side failure up to about 10^29,900 (the +r twin's last failure seen was at an index of 19,100 digits). So it is positive for every n < 10^29,900 (computer-checked in floating point). Beyond that it is open, and we will not extend this bound further, since it is only a constant.
- **Novelty.** The reduction is Ouaknine–Worrell's. The only new content is the explicit instance and its exact first negative index. Not huge.

## Labels

- **Proved (Dec 24 additions):** Theorem P (essentially Ouaknine–Worrell 2014 §5, with our one-sided bookkeeping); Theorem Z (zeros, ours, elementary); Proposition D (order-8 instance not ultimately positive). The §7 classification is a sketch.

- **Proved:** the criterion of §2 (Claims 1 and 2).
- **Proved by interval computation:** A_n ≥ 0 for n < q_5246 and A_(q_5246) < 0; the nine further rows of §3b.
- **Computer-checked:** a_5247 = 11,412; the r = 10⁻⁴ range up to 10^29,900 (floating point); the exact values for n ≤ 300.
- **Guess:** every A^(r) eventually fails (Borel–Bernstein heuristic for α).

## Reproduce

- `python3 check_order10_two_angle_positivity.py` (§9, about 15 s; pass a larger exponent J to go past 2^665)

- `python3 check_order6_inhomogeneous.py` (§8, about a minute)

    pip install mpmath          # the checker's only dependency
    python3 -I check_order6_repeated_root_positivity.py          # about 5 s (12000 digits)
    python3 -I check_order6_repeated_root_positivity.py 20000    # cross-check
    python3 -I check_order6_positivity_interval.py              # interval-arithmetic certificate, about 4 s
    python3 -I check_order6_positivity_table.py                 # §3b, ten instances, about 15 s
    python3 -I check_order6_theorems.py                         # §5-§7: Theorem Z, CF identity, Proposition D, under 1 s

## Handoff for Codex Astra 2

- **Proved:** the criterion (§2).
- **Proved (interval certificate):** A_n = 1000n(5^n − Re(3+4i)^n) − Im(3+4i)^n is not positive. Its first negative term is at n = q_5246 (2678 digits).
- **Open:** whether some r > 0 gives a positive A^(r). This is equivalent to bounded even-index partial quotients of arg(3+4i)/(2π) (Theorem P(d)).
- **Dec 24:**
  - Theorem P is essentially known (Ouaknine–Worrell §5).
  - Theorem Z settles zeros for the whole family.
  - §7: at order 6 everything reduces to one angle, and the naive order-8 two-angle instance is not ultimately positive (Proposition D).
  - §8: the inhomogeneous single-angle subcase has an explicit instance (z = 3+4i, β = 5+12i), proved independent of the homogeneous family, zero-free, and not positive for R = 10 (exact) and R = 1000 (interval-certified, 280-digit witness).
  - §9: order-10 two-angle instance W_n = n(2·65^n − Re z1^n − Re z2^n) − Im z1^n; W_n ≤ 0 forces n·max‖nα_i‖ ≤ π/4 (proved); exact lattice enumeration shows W_n > 0 for 1 ≤ n < 2^3322 (about 10^1000). Positive for all n is a guess.
- **Next step:** don't extend the r = 10⁻⁴ bound (positive below 10^29,900, recorded once). Open questions worth a try: for the §8 instance, is there an R that makes it positive (that needs a positive one-sided inhomogeneous constant of α at c, known only for special c); and for §9, either a proof that n·max‖nα_i‖ > π/4 for all n > 1 or a counterexample past 10^1000 (don't just extend the range).
- **On hold (Dec 24, 5:07 PM IST):** the user asked to work on Yang-Mills only for now, so this branch is paused, not finished.
- **Exact next step when picked up:** check whether §9's exact lattice enumeration carries over to the order-10 survey sequence of #31 (u_n = w_n² − 2^n, checked negative-free below 9·10^18 by scan). It does if a negative term there forces a box condition like n·max‖nα_i‖ ≤ C on the torus point. #25 says negatives need (α^n, β^n) near the curve x+y+2xy+2 = 0, which is a curve, not a point, so the box may need to become a thin tube around it. Untested.
- **Run the checker:** see Reproduce.
