# A zero-free order-six family with zeros modulo every modulus

This is an unconditional extension of the certificate on main, not a decision procedure. It also refines the modular lifting argument of [Bacik et al., Proposition 53](https://people.mpi-sws.org/~joel/publications/skolem_and_positivity_survey26.pdf#page=44) for Gaussian power sums with a linear term.

## Unique eventual modular zero on closed moduli

Let V(n) = 4 Σ_j c_j Re(z_j^n), with c_j integers and z_j Gaussian integers of odd norm. Let u(n) = n + b + V(n), with b an integer. Say M is closed if p²−1 divides M for every odd prime p dividing M. Any positive modulus divides a closed modulus: adjoin each necessary p²−1, and recurse only on its prime factors, which are strictly smaller than p. This adds finitely many prime powers.

**Theorem.** For every closed M, there is exactly one residue class modulo M on which u(n) is zero modulo M for all sufficiently large n. All sufficiently large n outside it are nonzero modulo M. In particular, every modulus has infinitely many zero positions modulo that modulus. The unique classes on closed moduli are compatible under reduction between closed moduli.

**Proof.** For an odd p, write D=p²−1. The ring of Gaussian integers modulo p^e is an unramified quadratic ring if p is inert, and a product of two copies of Z/p^eZ if p splits (lift the two simple roots of x²+1). In each local factor, a nonunit raised to n≥e vanishes modulo p^e. A unit raised to D is 1 modulo p, and raising further to p^s gives 1 modulo p^(s+1) by the binomial theorem. Thus, for n,n'≥e and 0≤s<e, if n'−n is divisible by D p^s, then V(n')≡V(n) modulo p^(s+1). For p=2 use D=1: for s=0,1 the factor 4 already suffices; for s≥2, z_j^4≡1 mod 8 (expand with real and imaginary parts of opposite parity), and successive squaring gives z_j^(2^s)≡1 mod 2^(s+1).

Fix the residues at the smaller primes in increasing prime order. At odd p these fix n modulo D, because D divides M and has no prime factor ≥p. At 2 there is no condition. On this branch, V(n) modulo p is constant for all sufficiently large n. Hence exactly one n modulo p makes n+b+V(n) vanish. When one has chosen a residue modulo p^s for s<e, the next p possible digits all have the same V(n) modulo p^(s+1), while n+b takes each of the p possible lifts once. Exactly one digit works. Choose representatives large enough to eliminate the nonunit terms; the Chinese remainder theorem permits all digits and the final joint choice. This proves both existence and uniqueness of the eventual residue class. For closed M|M', its class is the reduction of the class for M', by taking arbitrarily large representatives. ∎

## Infinitely many distinct order-six examples

For t≥0 put a=3+276t, X=2−2a+(a+4)i and Y=2a+2+(4−a)i, and define

    u_t(n) = n + 4 Re(X^n) + 8 Re(Y^n).

At t=0 this is the survey sequence; t=1 already has different characteristic roots. Every u_t is zero-free on n≥0, yet has zeros modulo every modulus. To prove zero-freeness, note X,Y are congruent to the original pair modulo both 12 and 23. Thus their fourth powers are 5 modulo 12 and their twelfth powers are −2i modulo 23. Any zero must have n=4k, then u_t(4k)≡4k+12 modulo 48, so n=12m with m positive and odd. For W=X^12 or Y^12, W≡−conj(W) modulo 23; for m=23^s h with 23∤h, iterate the binomial lifting rule and use oddness of m to get W^m≡−conj(W)^m modulo 23^(s+1). Therefore u_t(n)≡n modulo 23^(s+1) and v_23(u_t(n))=v_23(n)<∞. The modular theorem applies with b=0; both norms are 5(a²+4), which is odd.

The order is exactly six: the four nonzero, distinct Gaussian roots occur with nonzero coefficients and the term n requires the double root 1. They have common modulus √(5(a²+4))>1. The four Gaussian-root ratios cannot be roots of unity except possibly ±1 or ±i, the only roots of unity in Q(i). Neither conjugate pair consists of associates (neither component vanishes and the absolute components are unequal); across pairs 2a+2 is the largest absolute component and only occurs for Y and its conjugate. Ratios with 1 are excluded by modulus. Thus the recurrence is nondegenerate, with four equally dominant roots. Distinct t give strictly increasing common norms and hence distinct characteristic polynomials.

## Reproduce

    python3 -I check_skolem_gaussian_ghost_family.py

The check uses exact modular arithmetic to test the certificate, exhaust small closed moduli, and actually construct a zero modulo a much larger closed modulus; it does not replace the proofs. The family is constructed from the survey example, not a second independently posed open problem. The scope is Gaussian powers and a unit linear coefficient, not general Skolem.

