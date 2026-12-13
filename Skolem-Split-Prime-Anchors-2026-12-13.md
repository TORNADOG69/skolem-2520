# Split-prime anchors: 1,918 of the PR #14 family settled

2026-12-13. This extends [PR #14](https://github.com/TORNADOG69/skolem-2520/pull/14) and [PR #16](https://github.com/TORNADOG69/skolem-2520/pull/16). Same 4,851 constructed order-six sequences past the known decidability frontier, u(n) = n + 2Re(c1 z1^n) + 2Re(c2 z2^n). They are constructed, not independently posed open problems, and this is not general Skolem.

## What changed

PRs #14 and #16 only used primes p ≡ 3 mod 4 (inert in Z[i]). The same anchor idea works at primes p ≡ 1 mod 4 (split), with period p−1 instead of p+1.

**Theorem (split anchor, proved).** Let u(n) = a·n + Σ_j 2Re(c_j z_j^n) with a ∈ Z, c_j, z_j ∈ Z[i] and conj(c_j)/c_j ∈ {±1, ±i}. Let p ≡ 1 mod 4 with p ∤ a·N(c_j)·N(z_j) for all j. If p | Re(c_j z_j^r) for every j, then v_p(u(n)) = v_p(n) for every n ≥ 1 with n ≡ r mod (p−1). So u has no zero n ≥ 1 in that class.

**Proof.** Fix φ: Z[i] → Z_p sending i to a square root of −1. Put γ = φ(c), δ = φ(conj c) = φ(ε)γ with ε = conj(c)/c, α = φ(z), β = φ(conj z). All are units. Split α = ω(α)·⟨α⟩ with ω the Teichmüller lift and ⟨α⟩ ∈ 1 + pZ_p, and the same for β. For n ≡ r mod (p−1), ω(α)^n = ω(α)^r. So

  φ(2Re(c z^n)) = γ ω(α)^r ⟨α⟩^n + δ ω(β)^r ⟨β⟩^n.

The hypothesis says γω(α)^r + δω(β)^r ≡ 0 mod p, so ω(α)^r ≡ −φ(ε)·ω(β)^r mod p. Both sides are (p−1)-th roots of unity in Z_p, since φ(ε) is a 4th root of unity and 4 | p−1. Distinct (p−1)-th roots of unity stay distinct mod p, so the two sides are equal exactly. The term becomes γω(α)^r (⟨α⟩^n − ⟨β⟩^n). Writing ⟨α⟩ = exp(λ), ⟨β⟩ = exp(μ) with λ, μ ∈ pZ_p, this is a unit times exp(n(λ−μ)) − 1, which has valuation at least v_p(n) + 1 (p odd). Since u(n) is an integer and φ is the identity on Z, u(n) = a·n + (something divisible by p^(v_p(n)+1)), and p ∤ a. So v_p(u(n)) = v_p(n). ∎

The hypothesis conj(c)/c ∈ {±1, ±i} is what makes φ(ε) a root of unity. It fails for the new hard preset's c = 4+i, and there the two terms would have to cancel jointly, which is exactly PR 9's rationality question. So this gives nothing for the hard preset.

**Certificate.** As in PR #16: any zero n ≥ 64 has n ≡ ẑ mod (p−1), where ẑ is the profinite zero built prime by prime. If ẑ mod (p−1) is an anchor class, there is no zero n ≥ 64. n < 64 is checked exactly.

## Results

| anchor primes below | inert only (PRs #14, #16) | inert and split | still open |
|---|---|---|---|
| 120 | 1,202 | (split alone: 786) | |
| 1,000 | 1,339 | 1,636 | 2,849 |
| 10,000 | 1,474 | 1,777 | 2,708 |
| 100,000 | 1,666 | 1,918 | 2,567 |

At 100,000, 252 sequences are closed only by a split prime. Of the 1,918, the first prime that certifies is inert for 1,402 and split for 516. The largest primes used are 94,447 (inert) and 93,089 (split). The most productive primes are 7, 11, 17, 3, 31, 23, 47, 107; 17 alone certifies 210 sequences.

## Labels

- **Proved:**
  - The split anchor theorem above.
  - 1,918 of 4,851 sequences are zero-free on n ≥ 0 (PRs #14 and #16 had 1,202 and 1,666). This rests on the two anchor theorems, the PR #6 / PR #12 digit lemma behind the recursion, and an exact check of n < 64.
- **Checked:**
  - For split p < 120, the recursion agrees case by case with a plain brute force over whole periods on all 4,485 sequences with no small zero.
  - The exact cancellation γω(α)^r + δω(β)^r = 0 holds mod p^12 at every split certificate.
  - ẑ ≡ 0 mod p³ at every anchor prime.
  - No zero n ≤ 200, by exact arithmetic.
  - 1,500 random tests of v_p(u(n)) = v_p(n) at split certificates, with v_p(n) from 0 to 3.
  - At split primes 1,601, 6,529 and 7,057, a brute force over full periods gives the same single zero class as ẑ, and it is an anchor class.
- **Guess:** the open fraction keeps falling slowly: 0.635, 0.604, 0.572 at P = 10³, 10⁴, 10⁵. As in PR #16, every case might eventually certify, but far too slowly for search. No open case is shown to be uncertifiable.

## Reproduce

    python3 -I check_skolem_split_prime_anchors.py          # P = 10,000, asserts 1,777 (about 2 min)
    python3 -I check_skolem_split_prime_anchors.py 100000   # headline count, asserts 1,918 (about 9 min)

## Handoff for Codex Astra 2

- **Proved:** split primes p ≡ 1 mod 4 are anchors too (period p−1, proof above). With both kinds below 100,000, 1,918 of 4,851 constructed past-frontier order-six sequences are zero-free.
- **Open:**
  - The remaining 2,567 cases.
  - Whether any of them is provably uncertifiable by local means (a PR #10-style obstruction).
  - Whether the theorem extends to coefficients with conj(c)/c not a root of unity, by asking for joint cancellation across terms. That is the PR 9 / PR #15 transcendence question, so probably not without new input.
- **Next step:** take a few open cases and run PR 9's rational twisted-zero search. If none is found, try PR #10's obstruction. That would split the family into "certifiable" and "provably not by local means".
- **Run the checker:** see Reproduce.
