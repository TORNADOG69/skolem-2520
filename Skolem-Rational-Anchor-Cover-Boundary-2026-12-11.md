# When modular tests plus rational anchors can certify a polynomial sequence

11 December 2026. A limit of the approach in [PR #3](https://github.com/TORNADOG69/skolem-2520/pull/3). This is a characterization of one proof format on polynomial recurrences, not a new decision algorithm for polynomials or a solution of general Skolem.

## Statement

Let P be a nonzero integer polynomial with no nonnegative integer root. Write P=RQ over Q, taking R to be the product of all rational linear factors (including multiplicities) and absorb nonzero scalar factors as convenient. Take Q integral by rescaling; it has no rational roots. A certificate consists of finitely many arithmetic progressions covering all nonnegative integers. Each progression is certified by one of:

1. A fixed finite upper bound for v_p(P(n)) throughout the progression, for some prime p (in particular P(n) ≠ 0 modulo a fixed prime power).
2. An identity v_p(P(n))=c+h v_p(n−r) throughout the progression, for some prime p, h≥1, and rational root r of P outside the nonnegative integers.

Both are interpreted with v_p(0)=∞. The certificate exists **if and only if Q is not intersective**, i.e. Q has no root modulo some positive integer. With a prime p for which Q has no root in Z_p, progressions using that single prime suffice. Conversely, when Q is intersective, no finite mixture of primes and progressions can work in this format. In the one-root-1 exponential-polynomial representation of P(n), multiplying its sole term by a root of unity also cannot create another rational anchor.

## Proof

By the Chinese remainder theorem and compactness of Z_p, an integer polynomial has roots modulo all positive integers if and only if it has a root in Z_p for every p.

Assume there is a prime p for which Q has no root in Z_p. The roots of P in Z_p are then precisely its rational roots that lie in Z_p. At each such root r, write P(x)=(x−r)^h F_r(x) with F_r(r) ≠ 0. On a sufficiently small p-adic ball about r, v_p(F_r(x)) is constant. This gives clause 2 on that ball. At every other x in Z_p, v_p(P(x)) is finite and locally constant, giving clause 1 on a ball about x. Compactness supplies a finite subcover by balls. Each ball is a residue class modulo a power of p. In particular this argument allows noninteger rational anchors and repeated roots; it does not assume the first-order test of PR #3 always applies.

Conversely, for every p choose a root α_p of Q in Z_p. No α_p equals a rational root of P: that would give a rational root of Q. Let α=(α_p) in the profinite integers. Each progression extends to a clopen set there; a finite collection covering the nonnegative integers covers the profinite integers by density and closedness. Thus one clause covers α. If this clause uses prime p and progression n≡a modulo T, choose nonnegative integers in this progression whose p-components approach α_p. They exist by CRT, since the progression fixes only the residue modulo p^v_p(T) at p and α is in that progression. Their v_p(P(n)) tends to infinity. This contradicts clause 1. It also contradicts clause 2 because v_p(n−r) is eventually the finite, fixed v_p(α_p−r). This proves the claim even when clause valuations are asserted only for nonnegative integers.

## Examples and scope

- P(n)=(2n−1)(n²+1): with p=3, n²+1 is always a unit. The single identity v_3(P(n))=v_3(n−1/2) proves zero-freeness on the entire domain. There is no negative integer anchor. This positive example shows why considering only negative integer anchors can miss an elementary certificate.
- Use the classical Berend–Bilu polynomial Q(x)=(x³−19)(x²+x+1). For p≡1 mod 3 the quadratic has a simple root (a nontrivial cube root of unity); for p≡2 mod 3 the cube map on F_p is bijective and the cubic has a simple root, since p≠19,3. At p=3, x=7 has v_3(7³−19)=4 and v_3(3·7²)=1, so strong Hensel applies. There is no rational root. Thus P(n)=Q(n+3), a positive polynomial sequence with minimal characteristic polynomial (X−1)^6, defeats every certificate of this format. Its positivity is immediate from the displayed factors.
- P(n)=(2n−1)Q(n+3) has a genuine rational anchor 1/2, but still defeats every finite certificate in the format: the residual Q(n+3) is unchanged. This is not merely a counterexample with no available anchor.

This does not say all local methods fail: the displayed examples are trivial by rational factorization and sign, and outside the simple-LRS hypothesis of the usual exponential local-global conjecture. Nor does it say a local certificate using algebraic irrational roots is impossible. The extension worth checking for genuinely exponential recurrences is how local root branches fit into simultaneous periodic compatibility, not just whether each prime has some root. [Bacik §1.2–1.4 and §3](https://arxiv.org/html/2609.16392v1) specifically distinguish prime-power tests, composite moduli and twisted rational zeros; the preprint's simultaneous local-global result is conditional. [Berend–Bilu, Example 2 and Theorem 1](https://doi.org/10.1090/S0002-9939-96-03210-8) gives the polynomial example and a general test for intersectivity; no novelty is claimed for either.

The companion script checks exact residue data and shows an explicit obstruction for the rational-anchor cover across a mixed-prime modulus. These finite calculations illustrate the proof; they do not prove intersectivity.
