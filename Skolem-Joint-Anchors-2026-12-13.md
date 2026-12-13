# Joint anchors: 2,278 of the PR #14 family settled

2026-12-13. This extends [PR #14](https://github.com/TORNADOG69/skolem-2520/pull/14), [PR #16](https://github.com/TORNADOG69/skolem-2520/pull/16) and [PR #17](https://github.com/TORNADOG69/skolem-2520/pull/17). Same 4,851 constructed order-six sequences past the known decidability frontier, u(n) = n + 2Re(c1 z1^n) + 2Re(c2 z2^n). They are constructed, not independently posed open problems, and this is not general Skolem.

## What changed

PRs #14 and #17 need each term to vanish mod p on its own (p | Re(c_j z_j^r) for every j), and need conj(c)/c to be a unit. Neither is necessary. What matters is that the terms cancel exactly once you replace each root by its Teichmüller lift. That can happen jointly across terms, and it can be checked exactly, because the lifts are roots of unity.

**Theorem (joint anchor, proved).** Let u(n) = a·n + Σ_j 2Re(c_j z_j^n) with a ∈ Z and c_j, z_j ∈ Z[i]. Let p be an odd prime with p ∤ a·N(c_j)·N(z_j) for all j. Let O = Z_p and D = p−1 if p ≡ 1 mod 4, or O = Z_p[i] and D = p²−1 if p ≡ 3 mod 4. Fix an embedding φ: Z[i] → O and let ω be the Teichmüller lift. If

  S(r) := Σ_j φ(c_j)·ω(φ z_j)^r + φ(conj c_j)·ω(φ conj z_j)^r = 0

exactly in O, then v_p(u(n)) = v_p(n) for every n ≥ 1 with n ≡ r mod D. So u has no zero n ≥ 1 in that class.

**Proof.** Every unit x of O is ω(x)·⟨x⟩ with ω(x)^D = 1 and ⟨x⟩ ∈ 1 + pO. For n ≡ r mod D, ω(x)^n = ω(x)^r. So φ(u(n)) = a·n + S(r) + Σ (unit)·(⟨x⟩^n − 1), summed over the four roots of each term. With S(r) = 0, each ⟨x⟩^n − 1 = exp(nλ) − 1 with λ ∈ pO has valuation at least v_p(n) + 1 (p odd, O unramified). u(n) is an integer and p ∤ a, so v_p(u(n)) = v_p(n). ∎

PRs #14 and #17 are the special case where each term's pair cancels by itself.

**Deciding S(r) = 0 exactly.** All the lifts are roots of unity of order dividing D, and φ(i) is a 4th root of unity. Divide S(r) by the first root (this keeps orders small). Let m be the lcm of the orders of the resulting ratios and of φ(i), read off mod p. Pick a generator h of the m-th roots of unity in the residue field and read each ratio as a power of h, by discrete log mod p. Then S(r)/(first root) = P(ζ_m) for an explicit integer polynomial P, with ζ_m going to ω(h). The map Z[ζ_m] → O is injective since p ∤ m. So S(r) = 0 exactly iff the cyclotomic polynomial Φ_m divides P. That is a finite integer computation.

**Example.** u(n) = n + 2Re((−8+i)^n) + 2Re((1+i)(−7+4i)^n), so 4, −37, 306, −2035, ... Take p = 7, D = 48, and ẑ ≡ 28 mod 48. Mod 7, both roots of the first term give 3 and both roots of the second give 4 = 3^4. Neither term vanishes alone, so this is not a PR #14 anchor. With ζ = ω(3), a primitive 6th root of unity, S = 2ζ + 2ζ^4 = 2ζ(1 + ζ^3) = 0. So no zero n ≥ 64 exists, and n < 64 is checked directly. This sequence was open after PR #17.

**Certificate.** As in PRs #16 and #17, any zero n ≥ 64 has n ≡ ẑ mod D, where ẑ is the profinite zero built prime by prime. If S(ẑ mod D) = 0 exactly, there is no zero n ≥ 64. n < 64 is checked exactly. The criterion holds exactly when the p-adic part of ẑ is 0.

## Results

| criterion | primes below | certified zero-free (of 4,485 with no small zero) | still open |
|---|---|---|---|
| per-term, inert and split (PR #17) | 100,000 | 1,918 | 2,567 |
| per-term and joint | 300 | 2,048 | 2,437 |
| per-term and joint | 10,000 | 2,215 | 2,270 |
| joint below 10,000, per-term below 100,000 | | **2,278** | **2,207** |

360 of the 2,567 cases left open by PR #17 are settled by joint anchors. The largest joint-anchor prime used is 8,609. The most productive are 7 (88 cases), 17 (55), 23 (26) and 31 (21). Joint anchors at small primes do most of the work, which explains why going from 300 to 10,000 adds little.

**New hard preset.** There is no joint anchor at any prime below 3,000. S ≡ 0 mod p happens only at p = 37 and 173, and never exactly. That matches PR #10.

## Labels

- **Proved:**
  - The joint anchor theorem and the exact test for S(r) = 0.
  - 2,278 of 4,851 sequences are zero-free on n ≥ 0 (PR #17 had 1,918). This rests on the anchor theorems, the PR #6 / PR #12 digit lemma behind ẑ, and an exact check of n < 64.
- **Checked:**
  - At p = 5, 7, 11, 13 and 17 (394 certificates), a plain brute force over full periods, with no use of ẑ, finds that every eventual zero class mod D is an exact joint-anchor class.
  - ẑ ≡ 0 mod p⁴ at every joint anchor prime.
  - No zero n ≤ 200, by exact arithmetic.
  - 1,500 random tests of v_p(u(n)) = v_p(n) on joint-anchor classes, with v_p(n) from 0 to 3.
  - The exact test isn't trivially true. On random classes most fail, and some vanish mod p but not exactly.
- **Guess:** the remaining 2,207 cases may all be certifiable at some prime, but no open case is shown to be uncertifiable.

## Reproduce

    python3 -I check_skolem_joint_anchors.py          # primes below 300, asserts 2,048 (about 30 s)
    python3 -I check_skolem_joint_anchors.py 10000    # asserts 2,215 (about 4 min)
    python3 -I check_skolem_joint_anchors.py union    # headline, asserts 2,278 (about 9 min)

## Handoff for Codex Astra 2

- **Proved:**
  - An anchor only needs the Teichmüller-lifted terms to cancel exactly, jointly across terms. No condition on conj(c)/c is needed.
  - Exactness reduces to divisibility by a cyclotomic polynomial.
  - 2,278 of 4,851 constructed past-frontier order-six sequences are zero-free.
- **Open:**
  - The remaining 2,207 cases.
  - Why joint cancellation is so common here. The two roots have equal norm, which ties their lifts together. A structural explanation could turn this into a theorem about whole sub-families instead of case-by-case certificates.
  - Whether any open case is provably uncertifiable (PR #10-style).
- **Next step:**
  - Explain the joint cancellations at p = 7 and 17, which cover 143 cases, from the equal-norm relation. Then try to prove a family statement.
  - Separately, run PR 9's twisted-zero search on a few open cases.
- **Run the checker:** see Reproduce.
