# Local certificates for zero exclusion: two lemmas and a limitation

This follow-up to [the proof for the survey's order-six sequence](https://doi.org/10.5281/zenodo.25076696) gives exact intermediate results. It is not a solution to the general Skolem problem and makes no priority claim. See [Bacik et al., §6.3 and §8.3](https://people.mpi-sws.org/~joel/publications/skolem_and_positivity_survey26.pdf) for the broader context on p-adic zeros and twisted zeros. Write v_p for the p-adic valuation, with v_p(0) = infinity.

## 1. The survey sequence never repeats a value

Let X = −4 + 7i, Y = 8 + i, and u(n) = 4 Re(X^n) + 8 Re(Y^n) + n. For all distinct nonnegative m, n,

    v_2(u(n) − u(m)) = v_2(n − m).

Take n > m and write d = n − m. If d is not divisible by 4, the exponential difference is divisible by 4 and cannot change the valuation of d. Otherwise write d = 4 · 2^s · t, t odd. In the Gaussian integers,

    X^4 = −2047 + 3696i ≡ 1 (mod 16),
    Y^4 =  3713 + 2016i ≡ 1 (mod 16).

Squaring s times and raising to t shows that X^d − 1 and Y^d − 1 are divisible by 2^(4+s). Thus the exponential part of u(n) − u(m) is divisible by a higher power of 2 than d, which has valuation 2+s. This proves the identity. In particular u never repeats a value. Reduction gives a well-defined permutation on the residue classes modulo 2^k for every k ≥ 1. This also explains why exclusion using just one fixed power of 2 cannot show that zero is absent: every such modulus has a zero residue.

A separate extension of the mod-48/mod-23 argument: the sequence 4 Re((10+5i)^n) + 8 Re((11+2i)^n) + n never vanishes. Both bases have norm 125, fourth power 5 modulo 12, and twelfth power 6i modulo 23. The original proof only requires each twelfth power to be purely imaginary modulo 23, not specifically equal to −2i. The two fourth powers give n ≡ 36 modulo 48 as a necessary condition. If n = 12m with m odd and s = v_23(m), lift each relation w ≡ −conj(w) modulo 23 by s successive 23rd powers, then raise to the odd unit factor of m. This makes both real parts vanish modulo 23^(s+1). The surviving linear term n has valuation s.

## 2. An odd-prime certificate using a backward zero

Let u(n) = ℓ A^n v, where A is an integer square matrix and ℓ, v are integer row and column vectors. Let p be odd with p not dividing det A. Suppose T > 0 and G = A^T ≡ I modulo p. Assume there is a negative integer n₀ with u(n₀) = 0 in the backward rational continuation and

    v_p(ℓ A^n₀ (G − I) v) = 1.

Then for every n ≥ 0 in the class n ≡ n₀ modulo T,

    v_p(u(n)) = 1 + v_p((n − n₀)/T).

**Proof.** Set B = G − I and m = (n − n₀)/T, a positive integer. The matrix A and its inverse are p-integral. In the expansion of ℓ A^n₀ (I+B)^m v, the constant term is zero and the term linear in B has valuation 1+v_p(m). For j ≥ 2, the identity j·binom(m,j) = m·binom(m−1,j−1) and B ≡ 0 modulo p give valuation at least v_p(m)+j−v_p(j) ≥ v_p(m)+2, because p is odd. Thus no later term can cancel the first. This is a certificate for one branch, not an algorithm guaranteeing an anchor or a cover. The odd-prime hypothesis matters: at p=2 the scalar factor (−1)^m can equal 1 again even when its first difference has valuation 1.

**Example.** Take u(n) = Im((1+18i)^(n+1) − (10+15i)^(n+1)). Both Gaussian bases have norm 325 and are 1 modulo 3. Realize multiplication by the bases as two integral 2×2 blocks, take n₀ = −1, and use p=3 and T=1. The first difference has imaginary part 3. This proves v_3(u(n)) = 1+v_3(n+1) and hence nonvanishing for every n ≥ 0. The opening terms include 3 and −264: constant sign is not doing the work.

## 3. Why a single p-adic root need not decide a branch

Take u(n) = 2^n − 3 on n = 3+4k and let F(k) = 8·16^k − 3. Modulo 5, F(k) is zero for every k. For r ≥ 1, an integer solution modulo 5^r lifts uniquely from k modulo 5^(r−1) to k modulo 5^r: adding j·5^(r−1) changes F by 8·16^k·3·j·5^r modulo 5^(r+1). Thus the continuous p-adic interpolation of F has one root in the 5-adic integers. It is irrational. If this root were a/b in lowest terms, then b is a 5-adic unit and raising 16^(a/b) = 3/8 to b would give 16^a = (3/8)^b, impossible by their different 3-adic valuations in the rational numbers. In particular, arbitrary precision at one prime need not identify an integer zero or a rational anchor. This is an obstruction to that local strategy, not to other primes or to a general decision procedure.

## Reproduce the finite checks

    python3 check_skolem_local_certificates_20261211.py

The script uses only exact integer arithmetic. It checks the displayed Gaussian residues, tests the valuation identities on finite samples, and recomputes the first 5-adic digits in the obstruction example. The arguments above, not the samples, give the unbounded conclusions.
