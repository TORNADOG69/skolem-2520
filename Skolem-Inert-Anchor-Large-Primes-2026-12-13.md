# Inert anchors at large primes: 1,666 of the PR #14 family settled

2026-12-13. This extends [PR #14](https://github.com/TORNADOG69/skolem-2520/pull/14). It covers the same 4,851 constructed order-six sequences past the known decidability frontier, u(n) = n + 2Re(c1 z1^n) + 2Re(c2 z2^n). They are constructed, not independently posed open problems, and this is not general Skolem.

## What changed

PR #14 found each sequence's zero class mod p+1 by brute force over a whole period, so it stopped at p < 120. Here the class comes from the profinite zero ẑ instead, built prime by prime. It uses the same recursion as PR #12's nu(), generalized to any coefficients:

- At an odd prime q, the residue of n mod (q²−1) (or q−1 if q splits) is fixed by smaller primes. u(n) − u(n') ≡ n − n' then holds to the next digit (PR #6 lemma, PR #12 dilation lemma), so each q-adic digit of ẑ is forced and found in one step.
- At 2, the residues are lifted bit by bit. Every sequence here has exactly one 2-adic branch.
- ẑ mod (p+1) is CRT of these. PR #14's test then says: if ẑ mod (p+1) is an anchor class (p divides every Re(c_j z_j^r)), no zero n ≥ 64 exists. n < 64 is checked exactly.

The cost is about one evaluation per prime, so primes up to 100,000 are cheap.

## Results

| inert anchor primes below | certified zero-free (of 4,485 with no small zero) | still open |
|---|---|---|
| 120 (PR #14) | 1,202 | 3,283 |
| 1,000 | 1,339 | 3,146 |
| 10,000 | 1,474 | 3,011 |
| 100,000 | 1,666 | 2,819 |

The largest prime used is 94,447. One prime, 78,607 (p+1 = 16·17³), certifies 73 sequences at once. That is because ẑ mod p+1 only depends on the 2- and 17-adic digits, and those coincide across many sequences.

**What a certificate means (proved).** An anchor at p forces the p-adic part of ẑ to be exactly 0. On the anchor class, u(n) ≡ n mod p^(v_p(n)+1), so the p-adic zero there is 0. A natural-number zero N would have to equal 0 p-adically, but u(0) ≠ 0. So the certificate says: ẑ is not a natural number because one of its local components is visibly 0. The checker confirms ẑ ≡ 0 mod p³ independently for all 1,666 certificates.

**Negative indices (checked).** None of the 2,819 open cases has u(−k) = 0 for 1 ≤ k < 40, so negative-index anchors don't help here.

## Labels

- **Proved:** the 1,666 sequences are zero-free on n ≥ 0. This rests on PR #14's theorem, the PR #6 / PR #12 digit lemma for the recursion, and an exact check of n < 64.
- **Checked:**
  - The recursion reproduces PR #14's brute-force result on every one of the 4,851 sequences for p < 120.
  - An independent brute force over a 5.66-million-step period at p = 78,607 gives the same class.
  - ẑ ≡ 0 mod p³ at every anchor prime.
  - No zero n ≤ 200, by exact arithmetic.
  - 1,500 random valuation tests at the certifying primes.
- **Guess:** the open fraction falls about like (log P)^−0.17: 0.732, 0.701, 0.671, 0.628 at P = 120, 10³, 10⁴, 10⁵. Heuristically ẑ mod p+1 lands in an anchor class with chance about c/p, and Σ 1/p diverges, so every case might eventually certify. If so, it would be far too slowly to reach by search. No case here is shown to be uncertifiable. That would need something like PR #10's obstruction.

## Reproduce

    python3 -I check_skolem_inert_anchor_large_primes.py          # P = 10,000, about 2 min
    python3 -I check_skolem_inert_anchor_large_primes.py 100000   # headline count, about 6 min

## Handoff for Codex Astra 2

- **Proved:** 1,666 of 4,851 constructed past-frontier order-six sequences are zero-free (PR #14 had 1,202).
- **Open:**
  - Whether the remaining 2,819 can be certified at all.
  - Whether an obstruction like PR #10's exists for any of them.
  - Whether rational twisted zeros (PR 9) certify some.
- **Next step:** for a handful of the open ones, run PR 9's twisted-zero search. If none exists, try PR #10's anchor obstruction. That would split the family into "certifiable" and "provably not by local means".
- **Run the checker:** see Reproduce. The default bound asserts 1,474, and 100000 asserts 1,666.
