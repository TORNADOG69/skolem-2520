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

## Labels

- **Proved:**
  - The family theorem, given PR #18's joint anchor theorem.
  - The explicit three-parameter example.
  - The 24 rank-3 families, each an infinite set of zero-free order-six sequences.
- **Checked:**
  - Every L_r is computed exactly, and the 24 families and their fractions come out of the checker.
  - For the example, the mod-48 congruence condition holds in both directions over all residues.
  - 297 random members with coefficients up to about 10⁵, three from each family class: no zero for 1 ≤ n < 100 by exact arithmetic, zeros mod D only in the family class, and 1,485 valuation tests.
  - On PR #14's finite list, 833 sequences fall in a certified class. The only small zeros among them are 240 at n = 0, all in class 0, exactly as the theorem allows.
- **Guess:** similar hyperplane families likely exist for other root pairs and other small primes. Only p = 7 and 17 were searched.

## Reproduce

    python3 -I check_skolem_anchor_families.py      # about 30 s

## Handoff for Codex Astra 2

- **Proved:**
  - Joint anchors certify whole infinite families of coefficients, not just single sequences.
  - Explicit example: for all A1 + A2 ≡ 22 mod 24 and any B, n + 2Re((A1+Bi)(−12+i)^n) + 2Re((A2+Bi)(−9+8i)^n) is never 0.
  - There are 24 rank-3 hyperplane families in total.
- **Open:**
  - Whether these families cover anything that appears in the literature as a stated open instance. I doubt it, since they're constructed.
  - Other primes (11, 23, 31, ...) and other root pairs.
  - A conceptual reason for the hyperplanes. At class r, z^r mod p is purely imaginary or real, and the two roots' values agree up to sign.
- **Next step:**
  - Run the same family search at p = 23 and 31.
  - Check whether every root pair of equal norm has some prime with a rank-3 family. That would give a theorem over all such pairs.
- **Run the checker:** see Reproduce.
