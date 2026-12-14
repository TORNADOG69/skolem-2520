# An elementary torsion-point check for the survey's positivity curve

2026-12-14. Companion to draft #25, Section 0. This is a short exact proof of the same four torsion points, with a rational coefficient variant. It does not settle Positivity or the general Skolem problem.

## Classification

Let A,B be coprime positive integers, and F(x,y)=A(x+y)+B(xy+1). If A=B=1, F=(x+1)(y+1). Otherwise its root-of-unity pairs are (1,-1),(-1,1), with the following exceptions: for B=2A add (w,w),(w²,w²); for A=2B add (w,w²),(w²,w), where w is a primitive cube root. Thus A=1,B=2 gives the four points in #25.

## Proof

The symmetry y F_(A,B)(x,1/y)=F_(B,A)(x,y) allows B>A. Choose primes p dividing A+B and q dividing B. Since gcd(A,B)=1, p and q are different. Work in the ring of integers of a cyclotomic field containing x and y. At a prime above p, F reduces to -A(x-1)(y-1). After swapping x and y if needed, x reduces to 1. Its order is a power of p: a prime-to-p root reducing to 1 must be 1, as the geometric sum for a nontrivial root of order m would reduce to m, which is nonzero. Apply this to the prime-to-p part of x. At a prime above q, F reduces to A(x+y); hence eta=-y/x reduces to 1 and has q-power order by the same argument.

Put zeta=y/x=-eta. Then x solves B zeta X²+A(1+zeta)X+B over Q(eta). The conductors of Q(x) and Q(eta) are coprime; the degree formula follows directly from phi(mn)=phi(m)phi(n) for coprime m,n. Therefore [Q(x,eta):Q(eta)]=phi(ord x)≤2. Since ord x is a prime power, it is 1,2,3, or 4. Substituting x=±1 gives just the basic pairs. At order 4 the polynomial must be proportional to X²+1, forcing zeta=1 by the constant and leading terms, but then its linear coefficient is nonzero. At order 3 it is proportional to X²+X+1, forcing zeta=1 and B=2A. Substitution verifies the claimed pairs; swap coordinates and invert y as appropriate to recover the other orientation.

The classification also follows from Conway–Jones (1976), Theorem 7, via the expression A cos(u-v)+B cos(u+v) for x=e^(2iu), y=e^(2iv) after removing a common nonzero factor. No novelty is claimed for the classification. Source: https://mathweb.ucsd.edu/~tgrubb/trig_dio.pdf .

## Exact cross-check and scope

An independent finite check used 5,128,200 exact coefficient comparisons for coprime A,B≤12 with A≠B and x,y in the n-th roots of unity for n≤55. For x=X^i,y=X^j in Z[X]/(Phi_n), compare the coefficients of A(X^i+X^j)+B(X^((i+j) mod n)+1). Every vanishing pair matched the classification. The finite check is not used in the proof.

The curve also has infinitely many non-torsion points. Classifying its torsion points gives no effective global lower bound for the distance from (alpha^n,beta^n) to the curve. That bound remains open.
