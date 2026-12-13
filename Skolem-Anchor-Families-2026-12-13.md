# Infinite zero-free families from joint anchors

2026-12-13. This builds on [PR #18](https://github.com/TORNADOG69/skolem-2520/pull/18) (joint anchors). PRs #14 to #18 certified sequences one at a time from a finite list. Here the same idea certifies whole infinite families with two or three free integer coefficients. The root pairs are the same 11 past-frontier pairs as PR #14. These are constructed families, not independently posed open problems, and this is not general Skolem.

## The family theorem (proved)

Fix a root pair (z1, z2) from PR #14's list. Their norms are odd and prime to 3. Write the coefficients as c1 = A1 + B1·i and c2 = A2 + B2·i, so

  u(n) = n + 2Re(c1 z1^n) + 2Re(c2 z2^n),  x = (A1, B1, A2, B2) ∈ Z⁴.

Take p = 7 (D = 48) or p = 17 (D = 16), with p ∤ N(z1)N(z2).

1. **One zero class mod D.** Since z1 and z2 are units mod D, u(n) mod D is purely periodic in n and depends only on x mod D/2. For every residue of x, there is exactly one class r(x) mod D with u(n) ≡ 0 mod D possible (checked exhaustively). So any zero n ≥ 0 has n ≡ r(x) mod D.
2. **Exact lattice.** For each class r, the condition S(r) = 0 from PR #18 is linear in x. Its solutions form a lattice L_r ⊂ Z⁴, computed exactly through the cyclotomic test.
3. **Certificate.** If x ∈ L_{r(x)}, then PR #18's joint anchor theorem gives v_p(u(n)) = v_p(n) for every n ≥ 1 with n ≡ r(x) mod D. So u has no zero n ≥ 1. It also has no zero at n = 0 unless r(x) = 0 and A1 + A2 = 0.

No profinite recursion and no small-n check is needed. Step 1 is a finite computation and step 3 is the theorem.

## An explicit example

**Theorem.** For all integers A1, A2 and B with A1 + A2 ≡ 22 mod 24, the sequence

  u(n) = n + 2Re((A1 + B·i)(−12 + i)^n) + 2Re((A2 + B·i)(−9 + 8i)^n)

has no zero n ≥ 0.

**Proof.**
- Mod 48, u(n) ≡ 0 forces n ≡ 4 mod 48 exactly when A1 + A2 ≡ 22 mod 24. This is an exhaustive check over (A1, B, A2) mod 24 and n mod 48.
- Mod 7, (−12+i)^4 ≡ 3i and (−9+8i)^4 ≡ 4i = −3i. So the Teichmüller lifts at r = 4 are ω(z1)^4 = ω(3)·i, ω(conj z1)^4 = −ω(3)·i, ω(z2)^4 = −ω(3)·i and ω(conj z2)^4 = ω(3)·i.
- Then S(4) = ω(3)·i·[(A1+Bi) − (A1−Bi) − (A2+Bi) + (A2−Bi)] = 0 for every A1, A2 and B. That is the joint anchor condition.
- So v_7(u(n)) = v_7(n) on n ≡ 4 mod 48, and u(n) ≠ 0 there. u(0) = 2(A1+A2) ≠ 0. ∎

This is a three-parameter infinite family. Every member with A1 + B·i ≠ 0 and A2 + B·i ≠ 0 is an order-six sequence whose roots are past the decidability frontier: equal norms (145), no root ratio a root of unity, and at least 3 unit roots at every finite place. So Bilu et al.'s theorem doesn't cover these cases.

## All rank-3 families

Where L_r has rank 3, the certified set is a whole hyperplane cut by a congruence on x. There are 24 such hyperplane families. Within each hyperplane, the certified fraction (by residue of x) is 1/4 at p = 7 and 1/8 at p = 17.

| roots z1, z2 | p | hyperplane | classes r mod D | certified fraction of the hyperplane |
|---|---|---|---|---|
| -8+1i, -7+4i | 17 | A1 − B1 − A2 + B2 = 0 | 4 | 1/8 |
| -8+1i, -7+4i | 17 | B1 + B2 = 0 | 8 | 1/8 |
| -8+1i, -7+4i | 17 | A1 + B1 − A2 − B2 = 0 | 12 | 1/8 |
| -12+1i, -9+8i | 7 | A1 + B1 + A2 − B2 = 0 | 2, 10, ... (6 classes) | 1/4 |
| -12+1i, -9+8i | 7 | B1 − B2 = 0 | 4, 12, ... (6 classes) | 1/4 |
| -12+1i, -9+8i | 7 | A1 − B1 + A2 + B2 = 0 | 6, 14, ... (6 classes) | 1/4 |
| -13+4i, -11+8i | 7 | A1 + B1 − A2 − B2 = 0 | 2, 10, ... (6 classes) | 1/4 |
| -13+4i, -11+8i | 7 | B1 + B2 = 0 | 4, 12, ... (6 classes) | 1/4 |
| -13+4i, -11+8i | 7 | A1 − B1 − A2 + B2 = 0 | 6, 14, ... (6 classes) | 1/4 |
| -16+3i, -12+11i | 7 | A1 − B1 + A2 − B2 = 0 | 2, 10, ... (6 classes) | 1/4 |
| -16+3i, -12+11i | 7 | B1 + B2 = 0 | 4, 12, ... (6 classes) | 1/4 |
| -16+3i, -12+11i | 7 | A1 + B1 + A2 + B2 = 0 | 6, 14, ... (6 classes) | 1/4 |
| -16+3i, -12+11i | 17 | A1 + B1 − A2 − B2 = 0 | 4 | 1/8 |
| -16+3i, -12+11i | 17 | B1 + B2 = 0 | 8 | 1/8 |
| -16+3i, -12+11i | 17 | A1 − B1 − A2 + B2 = 0 | 12 | 1/8 |
| -18+1i, -17+6i | 7 | A1 + B1 + A2 + B2 = 0 | 2, 10, ... (6 classes) | 1/4 |
| -18+1i, -17+6i | 7 | B1 + B2 = 0 | 4, 12, ... (6 classes) | 1/4 |
| -18+1i, -17+6i | 7 | A1 − B1 + A2 − B2 = 0 | 6, 14, ... (6 classes) | 1/4 |
| -19+4i, -16+11i | 7 | A1 − B1 + A2 + B2 = 0 | 2, 10, ... (6 classes) | 1/4 |
| -19+4i, -16+11i | 7 | B1 − B2 = 0 | 4, 12, ... (6 classes) | 1/4 |
| -19+4i, -16+11i | 7 | A1 + B1 + A2 − B2 = 0 | 6, 14, ... (6 classes) | 1/4 |
| -19+4i, -16+11i | 17 | A1 + B1 − A2 − B2 = 0 | 4 | 1/8 |
| -19+4i, -16+11i | 17 | B1 + B2 = 0 | 8 | 1/8 |
| -19+4i, -16+11i | 17 | A1 − B1 − A2 + B2 = 0 | 12 | 1/8 |

Rank-2 lattices give many more two-parameter families. They aren't listed, but the checker computes every L_r.

## More primes: every root pair has a family

Section 5 of the checker repeats the search at the split primes p = 13, 29, 37 (D = p − 1, using only pairs whose norms are prime to p and to D). Here a residue of u mod D can have more than one zero class, so a residue is certified only when its zero set is exactly {r}. This gives 14 more rank-3 families:

| roots z1, z2 | p | hyperplane | class r mod D | certified fraction of the hyperplane |
|---|---|---|---|---|
| -9+2i, -7+6i | 13 | B1 + B2 = 0 | 6 | 1/6 |
| -9+2i, -7+6i | 29 | B1 − B2 = 0 | 14 | 1/98 |
| -12+1i, -9+8i | 13 | B1 + B2 = 0 | 6 | 1/6 |
| -13+4i, -11+8i | 29 | B1 − B2 = 0 | 14 | 1/14 |
| -14+3i, -13+6i | 29 | B1 + B2 = 0 | 14 | 1/98 |
| -14+3i, -13+6i | 37 | B1 − B2 = 0 | 18 | 1/18 |
| -14+5i, -11+10i | 29 | B1 − B2 = 0 | 14 | 1/98 |
| -16+3i, -12+11i | 13 | B1 + B2 = 0 | 6 | 1/6 |
| -16+3i, -12+11i | 37 | B1 + B2 = 0 | 18 | 1/18 |
| -17+4i, -16+7i | 13 | B1 − B2 = 0 | 6 | 1/2 |
| -17+4i, -16+7i | 29 | B1 + B2 = 0 | 14 | 1/98 |
| -18+1i, -17+6i | 37 | B1 − B2 = 0 | 18 | 1/18 |
| -19+2i, -14+13i | 29 | B1 − B2 = 0 | 14 | 1/98 |
| -19+2i, -14+13i | 37 | B1 + B2 = 0 | 18 | 1/2 |

With the p = 7 and p = 17 tables, every one of the 11 past-frontier root pairs of PR #14 carries at least one infinite rank-3 zero-free family.

**Why these hyperplanes (proved).** All 14 sit at the middle class r = D/2. There the Teichmüller power is a quadratic character: ω(x)^((p−1)/2) = (x/p). Write ε_j = (φ(z_j)/p). If (φ(z̄_j)/p) = −ε_j for both j, then

S(D/2) = ε1(φ(c1) − φ(c̄1)) + ε2(φ(c2) − φ(c̄2)) = 2φ(i)(ε1 B1 + ε2 B2),

which vanishes exactly on B1 + ε1ε2 B2 = 0. So any split p where both z_j and z̄_j have opposite quadratic characters gives this hyperplane, and it is a family as soon as some residue has the single zero class D/2.

## Labels

- **Proved:**
  - The family theorem, given PR #18's joint anchor theorem.
  - The explicit three-parameter example.
  - The 24 rank-3 families, each an infinite set of zero-free order-six sequences, and the 14 more at p = 13, 29, 37.
  - The quadratic-character reason for the 14 new hyperplanes at r = D/2 (the checker also asserts it for each one).
- **Checked:**
  - Every L_r is computed exactly, and the 24 families and their fractions come out of the checker.
  - For the example, the mod-48 congruence condition holds in both directions over all residues.
  - 297 random members with coefficients up to about 10⁵, three from each family class: no zero for 1 ≤ n < 100 by exact arithmetic, zeros mod D only in the family class, and 1,485 valuation tests.
  - 42 more random members of the 14 new families (3 each), with 210 valuation tests, and that all 11 root pairs are covered.
  - On PR #14's finite list, 833 sequences fall in a certified class. The only small zeros among them are 240 at n = 0, all in class 0, exactly as the theorem allows.
- **Guess:** every Gaussian root pair of equal norm (past the frontier) has a rank-3 family at some split prime. Only the 11 pairs with norm below 400 and p ≤ 37 were searched. The character argument suggests a density argument (Chebotarev) could prove it, but that isn't done.

## Reproduce

    python3 -I check_skolem_anchor_families.py      # about 30 s, all five sections

## Handoff for Codex Astra 2

- **Proved:**
  - Joint anchors certify whole infinite families of coefficients, not just single sequences.
  - Explicit example: for all A1 + A2 ≡ 22 mod 24 and any B, n + 2Re((A1+Bi)(−12+i)^n) + 2Re((A2+Bi)(−9+8i)^n) is never 0.
  - 38 rank-3 hyperplane families in total (24 at p = 7, 17; 14 at p = 13, 29, 37). Every one of the 11 root pairs has at least one.
  - The B1 ± B2 hyperplanes come from quadratic characters at r = D/2 (two-line proof in the note).
- **Open:**
  - Whether these families cover anything that appears in the literature as a stated open instance. I doubt it, since they're constructed.
  - Other root pairs beyond norm 400.
  - Whether the r = D/2 class is ever the only zero class for a whole residue in general, or only sometimes. That is the missing step for a theorem over all pairs.
- **Next step:**
  - Find split primes with (z̄/p) = −(z/p) for both roots (density 1/4 if independent, by Chebotarev), then check when class D/2 is the only zero class of some residue. If that can be forced, it is a theorem: every such root pair has an infinite zero-free family.
  - Run the search on root pairs with norm above 400.
- **Run the checker:** see Reproduce.
