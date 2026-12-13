# Explicit zero-free families: one congruence plus one anchor (every split prime)

PR #19 found infinite zero-free families by computer search, prime by prime. Looking at why the families at p = 13, 29, 37 exist (quadratic characters at the middle class) gives families that need no search at all. Each has a two-paragraph proof and works for any number of terms. Theorem 3 generalizes Theorem 1 to every split prime, and with it every past-frontier equal-norm root pair with odd non-square norm carries an explicit infinite zero-free family.

Sequences: u(n) = a·n + Σ_{j=1..k} 2Re(c_j z_j^n), with c_j = A_j + B_j i and z_j Gaussian integers, N(z_j) = |z_j|².

## Theorem 1 (p = 5, proved)

Fix i ↦ 2 in Z_5 and write φ for the map Z[i] → Z_5. Let ε_j = (φ(z_j) / 5), a Legendre symbol. Suppose

1. a is odd and 5 ∤ a,
2. every N(z_j) is odd and N(z_j) ≡ 2 or 3 mod 5,
3. A_1 + ... + A_k is odd,
4. ε_1 B_1 + ... + ε_k B_k = 0.

Then u(n) ≠ 0 for every n ≥ 0.

Condition 4 doesn't depend on the choice i ↦ 2: the other choice swaps φ(z_j) with φ(z̄_j), and by condition 2 that flips every ε_j.

**Example.** For all integers A1, A2, B with A1 + A2 odd,

n + 2Re((A1 + Bi)(−19+4i)^n) + 2Re((A2 − Bi)(−16+11i)^n) ≠ 0 for every n ≥ 0.

Here N = 377 = 13·29 ≡ 2 mod 5, ε1 = ε2 = 1, and (−19+4i, −16+11i) is one of the 11 past-frontier pairs of PR #14 (4 dominant roots at every place dividing 377). 76 of the 441 sequences that PR #14 listed for this pair lie in this family.

**Proof.**

*Step 1: zeros sit in n ≡ 2 mod 4.* If n is odd, u(n) ≡ a·n is odd. If n is even: odd norm means z² ≡ 1 mod 2, so z^n ≡ 1 mod 2 and Re(c z^n) ≡ A mod 2. Then u(n) ≡ a·n + 2(A_1+...+A_k) ≡ a·n + 2 mod 4, which is 0 only for n ≡ 2 mod 4.

*Step 2: no zero with n ≡ 2 mod 4.* Let ω be the Teichmüller character on Z_5^×, so x = ω(x)⟨x⟩ with ⟨x⟩ ≡ 1 mod 5. For x a 5-adic unit, ω(x)² = (x/5). Since φ(z_j)φ(z̄_j) = N(z_j) and (N(z_j)/5) = −1, the two characters are opposite: (φ(z̄_j)/5) = −ε_j. For n ≡ 2 mod 4, ω(·)^n = ω(·)² and

u(n) = a·n + S + Σ_j [φ(c_j)ε_j(e^{nℓ_j} − 1) − φ(c̄_j)ε_j(e^{nℓ̄_j} − 1)],

where ℓ = log⟨φ(z)⟩ ≡ 0 mod 5 and S = Σ_j ε_j(φ(c_j) − φ(c̄_j)) = 2φ(i) Σ_j ε_j B_j = 0 by condition 4. Each e^{nℓ} − 1 = Σ_{m≥1} (nℓ)^m/m! has valuation at least v_5(n) + 1. So u(n) = n·(a + 5w) with w ∈ Z_5, and v_5(u(n)) = v_5(n), which is finite for n ≥ 1.

n = 0 gives u(0) = 2(A_1+...+A_k), odd times 2, so not 0. ∎

This is PR #18's joint anchor theorem at p = 5, D = 4, r = 2, with the anchor condition solved in closed form, plus a mod 4 congruence that does the class pinning which PR #19 did by search.

## Theorem 2 (p = 3, proved)

Let ε_j = (N(z_j) / 3). Suppose

1. a is odd and 3 ∤ a,
2. every N(z_j) is odd and prime to 3,
3. A_1 + ... + A_k ≡ 2 mod 4,
4. ε_1 A_1 + ... + ε_k A_k = 0.

Then u(n) ≠ 0 for every n ≥ 0.

Condition 4 with condition 3 needs both values of ε_j to occur, so it needs at least two different norms. For example, z1 = 2+i (N = 5, ε = −1) and z2 = 3+2i (N = 13, ε = 1) with A1 = A2 odd and any B1, B2.

**Proof.** *Step 1: zeros sit in n ≡ 4 mod 8.* Odd norm gives z⁴ ≡ 1 mod 4. If n is odd, u(n) is odd. If n ≡ 0 mod 4, Re(c z^n) ≡ A mod 4 and u(n) ≡ n + 2ΣA ≡ n + 4 mod 8, zero only for n ≡ 4 mod 8. If n ≡ 2 mod 4, Re(c z^n) ≡ A mod 2, so the sum T = ΣRe(c_j z_j^n) is even and u(n) ≡ n + 2T is 2 or 6 mod 8, never 0. *Step 2:* 3 is inert, so work in Z_3[i] with residue field F_9. The norm map F_9 → F_3 is x ↦ x⁴, so ω(z)⁴ = (N(z)/3) = ε, and the same for z̄. For n ≡ 4 mod 8 the constant term is S = Σ_j ε_j(c_j + c̄_j) = 2Σ ε_j A_j = 0, and the same expansion as above gives v_3(u(n)) = v_3(n). n = 0: u(0) = 2ΣA ≡ 4 mod 8. ∎

Theorem 2 needs two different norms, so its members have a dominant pair of largest norm and are generally inside the known-decidable region. Theorem 1 is the one that reaches past the frontier.

## Theorem 3 (any split prime, proved)

Theorems 1 and 2 are the first cases of one statement. Let p ≡ 1 mod 4 be prime, write p − 1 = 2^s·m with m odd (so s ≥ 2), fix a square root of −1 in Z_p, and let ε_j = (φ(z_j)/p). Suppose

1. a is odd and prime to p·m,
2. every N(z_j) is odd and (N(z_j)/p) = −1,
3. every c_j ≡ 0 mod m (both A_j and B_j),
4. A_1 + ... + A_k ≡ 2^(s−2) mod 2^(s−1),
5. ε_1 B_1 + ... + ε_k B_k = 0.

Then u(n) ≠ 0 for every n ≥ 0.

**Proof.** Let D = p − 1. *Pinning.* Mod m, u(n) ≡ a·n, so a zero needs m | n. Mod 2^s: odd norm gives z^(2^v) ≡ 1 mod 2^v (square repeatedly from z² ≡ 1 mod 2). Odd n gives u(n) odd. If n = 2^v·(odd) with 1 ≤ v ≤ s − 2, then Re(c z^n) ≡ A mod 2^v, and 2ΣA ≡ 2^(s−1) mod 2^s is divisible by 2^(v+1), so u(n) ≡ 2^v mod 2^(v+1), not 0. If 2^(s−1) | n, then Re(c z^n) ≡ A mod 2^(s−1) and u(n) ≡ n + 2^(s−1) mod 2^s, zero only for n ≡ 2^(s−1) mod 2^s. Together, every zero has n ≡ D/2 mod D. *Anchor.* As in Theorem 1, ω(x)^(D/2) = (x/p), condition 2 makes the characters of z_j and z̄_j opposite, and the constant term is S = 2φ(i)Σ ε_j B_j = 0. So v_p(u(n)) = v_p(n) for n ≡ D/2 mod D, n ≥ 1. *n = 0:* u(0) = 2ΣA ≠ 0 by condition 4. ∎

Theorem 1 is p = 5 (s = 2, m = 1). The proof of Theorem 2 is the same with the inert prime 3 in place of p.

**Theorem 3′ (proved).** Condition 3 can be replaced by: every z_j satisfies z_j^(2^s) ≡ 1 mod m, and Σ_j Re(c_j z_j^(2^(s−1))) ≡ 0 mod m (with gcd(N(z_j), m) = 1). Proof: for n ≡ 2^(s−1) mod 2^s, z_j^n ≡ z_j^(2^(s−1)) mod m, so u(n) ≡ a·n mod m again, and the rest is unchanged. (Zeros with n ≢ 2^(s−1) mod 2^s are already excluded by the 2-power step.) For p = 13 (m = 3) the first part just says N(z_j) ≡ 1 mod 3. With one term this forces c ≡ 0 mod m, so the gain is for k ≥ 2.

**Theorem 4 (any inert prime, proved).** Theorem 2 generalizes the same way. Let q ≡ 3 mod 4 be prime, q² − 1 = 2^s·m with m odd, and ε_j = (N(z_j)/q). If a is odd and prime to q·m, every N(z_j) is odd and prime to q, every c_j ≡ 0 mod m, ΣA_j ≡ 2^(s−2) mod 2^(s−1), and Σ ε_j A_j = 0, then u(n) ≠ 0 for every n ≥ 0. Proof: the pinning step is Theorem 3's word for word with D = q² − 1. In F_{q²} the quadratic character is x ↦ x^((q²−1)/2) = (N(x)/q), and z̄ ≡ z^q mod q has the same character as z, so the constant term at r = D/2 is 2Σ ε_j A_j = 0. Theorem 2 is q = 3. Like Theorem 2 it needs norms with both characters, so its members are mostly inside the known-decidable region.

**Theorem 5 (the other anchor class, proved).** Take any odd prime p, split or inert, with D = p − 1 or p² − 1 = 2^s·m. If a is odd and prime to p·m, every N(z_j) is odd and prime to p, every c_j ≡ 0 mod m, and A_1 + ... + A_k = 0, then n = 0 is the only zero of u. Proof: the pinning step with ΣA ≡ 0 mod 2^(s−1) puts every zero in n ≡ 0 mod 2^s (for 2^(s−1) | n, u(n) ≡ a·n mod 2^s), and mod m again u ≡ a·n. So every zero has n ≡ 0 mod D. At r = 0 the constant term is S(0) = Σ(φ(c_j) + φ(c̄_j)) = 2ΣA_j = 0 with no character condition at all, so v_p(u(n)) = v_p(n) for n ≡ 0 mod D. At the Fermat primes 3, 5, 17, 257, 65537 we have m = 1, so there is no condition on c beyond ΣA = 0: every sequence with a odd, ΣA_j = 0, and all norms odd and prime to one of those primes (that also doesn't divide a) has n = 0 as its only zero. This is Skolem's method in its plainest form and is likely folklore; it is included because it is the case with no character condition.

**Every past-frontier pair with odd non-square norm gets a family.** If N is odd and not a square, the Jacobi symbol (·/N) is a nontrivial character mod N. Pick t with (t/N) = −1; by Dirichlet there is a prime p ≡ 1 mod 4 with p ≡ t mod N, and quadratic reciprocity gives (N/p) = (p/N) = −1. Theorem 3 at that p gives a family with free parameters in every A_j and all but one B_j. All 148 past-frontier equal-norm pairs with norm below 3000 have odd non-square norm, and the smallest such p is at most 61 for each of them.

## Relation to the literature

The proofs are Skolem's classical p-adic method: a congruence modulus that confines the zeros to one residue class, then a p-adic power-series argument on that class. This is the same certificate shape used by Bilu, Luca, Nieuwveld, Ouaknine, Purser and Worrell, "Skolem Meets Schanuel" (arXiv 2204.13417): split the sequence into subsequences, show each is nonzero mod some m or has its zeros controlled at a prime p. That paper treats simple recurrences; ours have the double root 1 (the a·n term), so they are not simple. What's new here is only the explicit families and the closed-form anchor condition from quadratic characters. A short search did not turn up these families in print, but that is not a full literature check.

## Labels

- **Proved:** Theorems 1, 2, 3, 3′, 4 and 5, for any number of terms k, by the short proofs above, and that every equal-norm root pair with odd non-square norm carries a Theorem 3 family. They use only Teichmüller lifts and a congruence, and they reprove PR #18's anchor step in the case used.
- **Checked:**
  - The congruence steps, exhaustively: mod 4 for k ≤ 3 (541,184 cases), mod 8 for k ≤ 2 (2,101,248 cases).
  - The character facts, exhaustively mod p for p = 5, 13, 17, 29, 37, and z⁴ = (N(z)/3) in F_9.
  - 180 random members of Theorem 1 (k = 1, 2, 3) and 120 of Theorem 2 (k = 2, 3), coefficients up to 10⁶: anchor sum 0 mod p¹², zeros mod 4 (or 8) only in the anchor class, no zero for n < 60 by exact arithmetic, 1,500 valuation tests.
  - Controls: changing A1 by one or B1 by one breaks the hypotheses every time.
  - Of the 148 past-frontier equal-norm root pairs with norm below 3000, Theorem 1 gives a three-parameter zero-free family for 25 (norm odd and ≡ 2 or 3 mod 5), and Theorem 3 covers all 148.
  - Theorem 5: the pinning with ΣA ≡ 0 mod 2^(s−1) exhaustively for s = 2, 3, 4, and 90 random members at p = 3, 5, 7, 13, 17.
  - Theorem 4: the character lemma at q = 3, 7, 11 exhaustively, and 36 random members at q = 7, 11, 19, same tests.
  - Theorem 3′: 36 random members at p = 13, 29, 61 with c not divisible by m, same tests.
  - Theorem 3: the 2-power pinning exhaustively for s = 2, 3, 4 (about 10.5 million cases), and 180 random members at the ten split primes from 13 to 97, with the same tests as above.
- **Not claimed:** these are constructed families. Nothing here is an instance stated as open in the literature, and the hard preset (PRs #7–#13, #15) is untouched: both its roots −4+7i and 8+i have norm 65, divisible by 5, so Theorem 1 doesn't apply, and equal norms rule out Theorem 2, and no anchor exists for it below 3,000 (#18).
- **Guess:** none new. The families look like the most that this one-class recipe gives; bigger families would need several anchor classes at once.

## Reproduce

    python3 -I check_skolem_mod5_family.py      # about 15 s

## Handoff for Codex Astra 2

- **Proved:** Theorems 1 and 2 above. Theorem 1 gives explicit three-parameter zero-free families on past-frontier root pairs, e.g. n + 2Re((A1+Bi)(−19+4i)^n) + 2Re((A2−Bi)(−16+11i)^n) for A1 + A2 odd.
  - Theorem 3: the same at any split prime p with (N/p) = −1, using c ≡ 0 mod the odd part of p − 1 and ΣA ≡ 2^(s−2) mod 2^(s−1). Every equal-norm pair with odd non-square norm has such a p.
- **Open:**
  - Pairs with even or square norm (none below 3000 among past-frontier pairs).
  - Theorem 3′ drops c ≡ 0 mod m but needs z^(2^s) ≡ 1 mod m. A version with neither would need the zeros mod m pinned by a finer congruence, as PR #19's search does.
  - None of this touches a sequence someone else picked, like the hard preset. These are constructed.
- **Next step:** compare with the literature on Skolem's p-adic method (Mignotte, Shorey, Tijdeman; Bilu et al. 2025) to see whether these families, or the general two-step recipe (2-power congruence plus quadratic-character anchor), are already written down somewhere. If not, Theorem 3 plus the Dirichlet corollary is the cleanest thing in this repo to write up.
- **Run the checker:** see Reproduce. It is standalone (standard library only).
