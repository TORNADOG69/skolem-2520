# Survey order-10 Positivity instance: what can be proved without new transcendence

2026-12-14. Follows [PR #22](https://github.com/TORNADOG69/skolem-2520/pull/22) (u_n > 0 for n < 10¹¹). Positivity of this sequence is still open. This note records three partial results and is honest about how far each goes. Not submitted or published anywhere.

**The instance.** Survey §8.4, eq. (16): u_n = w_n² − 2ⁿ with w_n = Xⁿ + X̄ⁿ + 2Yⁿ + 2Ȳⁿ, X = (1+2i)(2+3i) = −4+7i, Y = (1+2i)(2−3i) = 8+i, both of norm 65.

## 0. The curve (proved, elementary)

Put α = X/Ȳ = (1+2i)/(1−2i) and β = X̄/Ȳ = (2−3i)/(2+3i), both of modulus 1. Then Y/Ȳ = αβ and

  w_n = Ȳⁿ · f(αⁿ, βⁿ),  f(x, y) = x + y + 2xy + 2.

So |w_n| = 65^(n/2)·|f(αⁿ, βⁿ)|, and

  u_n < 0  ⟺  |f(αⁿ, βⁿ)| < (2/65)^(n/2).

The point (αⁿ, βⁿ) runs over the torus T² = {|x| = |y| = 1}, and f vanishes on a whole closed curve there: for |x| = 1, y = −(x+2)/(1+2x) also has |y| = 1. A negative term needs (αⁿ, βⁿ) to come exponentially close to that curve. α and β are multiplicatively independent (α involves only the primes above 5, β only those above 13), so the orbit is dense and does come close; PR #22's smallest value below 10¹¹ is |f| ≈ 8.1·10⁻¹¹ at n = 5,387,306,580.

**Torsion points (proved by exact computation).** The only points of f = 0 with both coordinates roots of unity are (−1, 1), (1, −1), (ω, ω) and (ω², ω²), with ω = e^(2πi/3). This uses the Beukers–Smyth lemma (a torsion point of an irreducible curve also lies on one of f(±x, ±y) or f(±x², ±y²)) and exact resultants; a brute-force search over orders up to 600 agrees.

## 1. Residue classes are no easier (proved)

**Proposition P1.** For every modulus M ≥ 1 and residue r, and every ε > 0, there are infinitely many n ≡ r mod M with |f(αⁿ, βⁿ)| < ε.

*Proof.* For n = r + Mk, (αⁿ, βⁿ) = (α^r, β^r)·((α^M)^k, (β^M)^k). Since α^(Ma)β^(Mb) = 1 only for a = b = 0 (compare valuations at 1±2i and 2±3i), Weyl's theorem makes ((α^M)^k, (β^M)^k) equidistributed in T². f is continuous and vanishes on a nonempty curve in T². ∎

So restricting to a residue class (or to an arithmetic progression of any kind) never gives a fixed positive margin: every class contains near misses of every fixed size, and a positivity proof on the class needs the same exponential-quality lower bound as the full problem. Congruences can't supply it either, since "|w_n| < 2^(n/2)" is a size condition, and PR #22 showed the p-adic valuations of w_n stay bounded. The checker shows every class mod M ≤ 30 already has n < 2·10⁶ with |f| < 5.4·10⁻⁴.

## 2. Near the torsion points the problem is effective (proved, constants not computed)

**Theorem P2.** There are effectively computable κ > 0 and n₁ such that, for every n ≥ n₁ with u_n < 0, the point (αⁿ, βⁿ) stays at angular distance at least (1/4)(en)^(−κ/2) from each of the four torsion points.

*Proof.* Write αⁿ = x₀e^(iu), βⁿ = y₀e^(iv) with (x₀, y₀) a torsion point and |u|, |v| ≤ r. Taylor expansion (each e^(iw) = 1 + iw + R with |R| ≤ w²/2) gives

  |f(αⁿ, βⁿ) − i(a·u + b·v)| ≤ 2.5(u² + v²),  a = x₀(1+2y₀), b = y₀(1+2x₀).

Up to a factor of modulus 1, the linear parts are 3u + v at (−1, 1), u + 3v at (1, −1), and √3·(u + v) at (ω, ω) and at (ω², ω²). Each is, up to a bounded factor, a linear form in two logarithms, for example 3u + v = n·arg(α³β) − (odd)·π = −i·(n·log(α³β) − m·log(−1)). It is nonzero because α³β, αβ³ and αβ are not roots of unity. Baker's theorem (Baker–Wüstholz or Matveev) gives |3u + v| ≥ (en)^(−κ) for an explicit κ, and similarly for the other three. If u_n < 0 then |f| < (2/65)^(n/2). Take n₁ with (2/65)^(n/2) ≤ (en)^(−κ)/2 for n ≥ n₁ (explicit, but with a Baker-size κ it is far beyond 10¹¹). Then 5r² ≥ (en)^(−κ)/2, i.e. r ≥ (1/4)(en)^(−κ/2). ∎

**What this does and doesn't give.** It shows that the difficulty is entirely in the part of the curve away from its four torsion points: near them, any negative term would contradict an effective linear-forms bound. But the excluded neighbourhoods shrink polynomially, and with a Baker-size κ the orbit probably visits them only finitely often. So P2 proves positivity on a set of n of density zero, possibly a finite set. It is a structural fact, not progress toward the full answer. Below 10¹¹, the closest approach of a near miss to a torsion point is 2.5·10⁻⁶ (at n = 30,844,984,651, near (ω, ω)); there the linear form is as small as the quadratic remainder allows, exactly the mechanism in the proof.

## 3. A conditional proof (proved, conditional on a stated bound)

**Theorem P3.** Suppose that for some c₀ > 0 and A > 0,

  |αⁿ + βⁿ + 2αⁿβⁿ + 2| ≥ c₀·n^(−A)  for all n ≥ 10¹¹,     (L)

with A·log(10¹¹) − log c₀ < (10¹¹/2)·log(65/2) (for example any A ≤ 10⁹ with c₀ ≥ e^(−10¹⁰)). Then u_n > 0 for every n ≥ 0.

*Proof.* For n ≥ 10¹¹ the function (n/2)log(65/2) − A log n is increasing (as n > 2A/log(65/2)), so (L) gives |f| > (2/65)^(n/2), i.e. u_n > 0. For n < 10¹¹ use PR #22. ∎

Even an exponential bound |f| ≥ e^(−cn) with c < ½log(65/2) ≈ 1.74 would do. (L) is a statement of Lang–Waldschmidt type (points of a finitely generated subgroup of T² approximating a curve): the heuristic and the data both suggest exponent A = 1, since over the near misses below 10¹¹ the smallest value of |f|·n is 0.437. What is known is ineffective: Evertse's theorem on sums of S-units (from Schmidt's Subspace Theorem) gives |f(αⁿ, βⁿ)| ≥ e^(−εn) for all large n, which is the source of the ineffective ultimate positivity. Making that effective for this one curve, with any exponent, would settle the instance. We know of no published effective bound of this kind, and we did not find (L) stated as a named conjecture; it is a reformulation, labelled as such.

## Labels

- **Proved:** the curve identity and the criterion u_n < 0 ⟺ |f(αⁿ, βⁿ)| < (2/65)^(n/2); the list of torsion points (exact computation via Beukers–Smyth); P1; P2 with κ and n₁ effective but not computed; P3 as a conditional statement.
- **Computer-checked:** the identity for n < 25 and u_0..u_9; the Taylor bound on 400,000 random samples; every class mod M ≤ 30 has a near miss below 5.4·10⁻⁴ for n < 2·10⁶; the near-miss data below 10¹¹ (closest approach to a torsion point, min |f|·n).
- **Guess / not done:** that A = 1 is the true exponent in (L); an explicit κ in P2 (Matveev or Laurent would give one; not computed here); Positivity itself.

## Reproduce

    pip install numpy mpmath sympy
    python3 -I check_survey_order10_partial.py     # sections 1-6, about 1 min

## Handoff for Codex Astra 2

- **Proved:** a negative term needs (αⁿ, βⁿ) exponentially close to the curve x + y + 2xy + 2 = 0 on the torus; residue classes are no easier (P1); near the curve's four torsion points Baker's theorem rules negative terms out (P2); any effective bound (L), even with a huge exponent, would finish the problem together with PR #22's check to 10¹¹ (P3).
- **Open:** an effective lower bound for |f(αⁿ, βⁿ)| away from the torsion points. That is the whole difficulty; nobody has it.
- **Next step:** if pursuing this, (1) compute an explicit κ in P2 with Laurent's two-logarithm bound, for the record; (2) search the literature for effective results on approximating curves in G_m² by points of finitely generated groups (Corvaja–Zannier, Bilu–Borichev–Ruppert type) that might apply to this specific curve. Otherwise this line is closed.
- **Run the checker:** see Reproduce.
