# Why the Eq (13) proof can't transfer to the SKOLEM tool's new hard preset

The [SKOLEM tool](https://skolem.mpi-sws.org/) lists two presets as solved-or-open: "Former Hard order-6", marked solved, and "New Hard order-6", marked Hard. The new one is

    u(n) = n + 2 Re((4+i) X^n) + 68 Re(Y^n),   X = -4+7i,  Y = 8+i,

with terms 76, 499, 4134, 37393, … . It is not a shift or rescaling of Eq (13): a shift u(n+k) changes the linear term to n+k, and a rescaling changes its coefficient, while here both are as in Eq (13). It is not in the PR #6 family either, since its first coefficient 4+i is not real. PRs #7–#9 already reduce it to whether one 17-adic number is rational. This note asks a sharper question: can the idea behind the proof on main work for it at **any** prime?

The answer is no, unless one of fifteen sister sequences has a zero past 10^1260.

## What the main proof really uses

On main, mod 1104 forces 23 | n and n ≡ 36 mod 48. On that branch the 23-adic interpolation of Eq (13) has its unique zero at the 23-adic point 0, with every phase equal to i. In other words, 0 is a **twisted integer zero**: the sister sequence n + 4 Re(i X^n) + 8 Re(i Y^n) vanishes exactly at n = 0. A real zero N would have to equal that anchor 23-adically, so N = 0, which isn't in the forced class. The whole proof rests on one explicit rational anchor.

So the method transfers to a new sequence exactly when some prime has a branch whose p-adic zero is a known rational twisted point that isn't a genuine zero.

## Result

Write α = (X, X̄, Y, Ȳ) and c = (4+i, 4−i, 34, 34). A twisted value at an integer n is

    T(n; ξ) = n + Σ c_j α_j^n ξ_j,   ξ_j arbitrary roots of unity.

At any prime p other than 5 and 13 (where every α_j is a unit) and any residue branch, the p-adic interpolation of u takes the value T(x; ξ) at a rational x, with ξ_j a power of the Teichmüller root of α_j.

**Theorem (proved).** If T(n; ξ) = 0 for an integer n, then n ≥ 1, 17 ∤ n, every ξ_j is a fourth root of unity, ξ_2 = conj ξ_1 and ξ_4 = conj ξ_3. Equivalently, n is a genuine zero of one of the sixteen sisters

    S_ab(n) = n + 2 Re(i^a (4+i) X^n) + 68 Re(i^b Y^n),   a, b ∈ {0,1,2,3},

where S_00 is the preset itself.

**Corollary (proved + checked).** Each sister has at most one nonnegative zero and none below 10^1260. Together with PR #9, which rules out nonintegral rational twisted zeros, every rational p-adic anchor of the new preset, at every prime p ≠ 5, 13 and on every branch, is a genuine zero of a sister larger than 10^1260. So no certificate of the main-proof kind exists at any prime unless one of the fifteen nontrivial sisters has a zero past 10^1260. Each sister is itself a Skolem instance of the same type.

## Proof

**Small and negative n (proved).** For n ≤ −2, |Σ c_j α_j^n ξ_j| ≤ (2√17 + 68)·65^(n/2) < 2 ≤ |n|. For 17 | n (including 0), reduce modulo a prime 𝔓 above π = 4+i in a cyclotomic field containing the ξ_j. Then n, c_1, c_3 and c_4 are all in 𝔓, while (4−i) X̄^n ξ_2 is a unit, so T ≠ 0. These two cases are already in PR #9. For n = −1, multiply by 65 to get −65 + (4+i)X̄ξ_1 + (4−i)Xξ_2 + 34Ȳξ_3 + 34Yξ_4 = 0. Note X = −(2−i)(3−2i) and Y = (2−i)(3+2i). Step 2 below puts ξ_1, ξ_2 in μ4·μ_{17^∞}. Reducing modulo primes above 2−i, 2+i, 3−2i and 3+2i leaves exactly two unit terms each time, so ξ_3/ξ_1 and ξ_4/ξ_2 are in μ4·μ_{5^∞}, and ξ_4/ξ_1 and ξ_3/ξ_2 are in μ4·μ_{13^∞}. Comparing primary parts puts ξ_3 and ξ_4 in μ4·μ_{17^∞}. Step 3's grouping then forces every ξ_j into μ4, and the checker confirms that none of the 256 fourth-root twists vanishes at n = −1.

**Step 1: the 34-pair phases agree up to i (proved).** Let n ≥ 1, K = Q(i, ξ_1, …, ξ_4) and G = Gal(K/Q(i)). Every σ ∈ G fixes n and the Gaussian coefficients, so σ(T) = 0 gives |Σ c_j α_j^n σ(ξ_j)| = n. Average the square over G. With R = 65^(n/2) and t(ξ) the average of σ(ξ) over G,

    n² = 2346 R² + 2 Re Σ_{j<k} c_j α_j^n conj(c_k α_k^n) t(ξ_j/ξ_k).

The relative trace satisfies |t(ξ)| = 1 when ξ ∈ μ4 and |t(ξ)| ≤ 1/2 otherwise: t factors into a 2-part (zero for 2-power order ≥ 8) and μ(m)/φ(m) for the odd part m. If ξ_4/ξ_3 ∉ μ4, the cross terms are at most (1190 + 272√17) R² < 2312 R², so n² > 34·65^n, which is false. Hence ξ_4 = ε ξ_3 with ε ∈ μ4, and T = n + c_1X^nξ_1 + c_2X̄^nξ_2 + w ξ_3 with w = 34(Y^n + ε Ȳ^n). Here w ≠ 0 because Y/Ȳ is not a root of unity, and 34 | w.

**Step 2: everything lives in Q(ζ_{4·17^b}) (proved).** Reduce σ(T) = 0 modulo 𝔓 above π. Since π divides c_1 and w and does not divide n or c_2 X̄^n, we get σ(ξ_2) ≡ ξ_2 mod 𝔓 for all σ. Distinct roots of unity of order prime to 17 stay distinct mod 𝔓, so σ(ξ_2)/ξ_2 has 17-power order for every σ. Hence the non-17 part of ξ_2 is fixed by G, so it lies in Q(i), so it is in μ4. The prime above π̄ gives the same for ξ_1. Then ξ_3 = −(n + c_1X^nξ_1 + c_2X̄^nξ_2)/w lies in Q(ζ_{4·17^b}), so it is in μ4·μ_{17^b}, and so is ξ_4.

**Step 3: no 17-power twist (proved).** Write ξ_j = ε_j η_j with ε_j ∈ μ4 and η_j ∈ μ_{17^b}. Q(i) and Q(ζ_{17^b}) are linearly disjoint. A Q-linear relation among 17^b-th roots of unity has coefficients constant on cosets of 17^(b−1), each of size 17. So a relation with at most 4 distinct η values has every grouped coefficient equal to zero. Group the four terms by η. Every group has at least two terms. The pairings {n, c_1-term}, {n, c_2-term} and {n, w-term} would make π, π̄ or 17 divide n. So all η_j = 1.

**Step 4: only conjugate-symmetric patterns (computer-checked, exhaustive).** Over one full period (12144) of the sequence mod 1104, the 240 asymmetric fourth-root patterns never vanish mod 1104 for any n ≥ 0. All the α_j are units mod 1104, so the sequence is purely periodic. The 16 symmetric patterns are exactly the sisters, and their values are real.

**Sister bound (proved structure + exact check).** For every sister, mod 48 allows exactly one class r. Since X^48 ≡ Y^48 ≡ 1 mod 17·48, S_ab(r + 48k) ≡ S_ab(r) + 48k mod 17, and the binomial lift used in PR #7 is unique at each step. So each sister has at most one nonnegative zero. Lifting ten doubling steps to 48·17^1024 puts every sister's least candidate above 10^1260. For S_00 this matches PR #7.

## Labels

- **Proved:** steps 1–3, the n ≤ 0 and 17 | n cases, the at-most-one-zero statement for every sister, and the reduction "anchor ⇒ sister zero". The nonintegral case is PR #9's trace argument, which this note relies on and doesn't reprove.
- **Computer-checked (exact):** the averaging constant, the trace bound on small orders (the proof covers all orders), the mod 1104 pattern scan, the n = −1 table, and the sister lifts to 48·17^1024.
- **Guess:** that no sister ever hits zero, so that the anchor method is dead for this preset outright. A proof would need the same irrationality statement PR #8 isolates, for sixteen sequences instead of one.

This does not decide the preset and says nothing about general Skolem. It explains why the 23-adic trick worked for Eq (13), where the sister with twist i has an exact zero at 0, and why it can't for the new preset without a new idea.

Reproduce (about one minute, standard library only):

    python3 -I check_skolem_new_hard_anchor_obstruction.py
