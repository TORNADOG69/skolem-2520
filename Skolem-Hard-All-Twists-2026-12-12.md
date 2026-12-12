# A conductor-independent obstruction to fractional twisted zeros

This note strengthens the rationality calculation in [PR #8](https://github.com/TORNADOG69/skolem-2520/pull/8) for the [SKOLEM tool's](https://skolem.mpi-sws.org/) independent hard preset beginning 76, 499, 4134, 37393. It does not settle that sequence. The new point is that the obstruction works for **all** root-of-unity twists, with no restriction on their conductors, not merely for the surviving 17-adic interpolation.

## Radical exclusion

Let A be a nonzero Gaussian integer. Assume that A has valuation 1 at a Gaussian prime above 5 and at one above 13, and valuation 0 at the conjugate of the chosen prime above 5. Then no solution to t^b = A^a, where b > 1 and gcd(a,b) = 1, belongs to a cyclotomic field.

Indeed, suppose t is in Q(ζ_M), enlarging M to include i. Both 5 and 13 split in Q(i). At either chosen prime over p, the p-adic valuation of A is 1, and the ramification index of the cyclotomic extension (also relative to Q(i)) is e_p = φ(p^v_p(M)), with φ(1) = 1. This follows by separating the p-power conductor, which gives a totally ramified local cyclotomic extension, from the prime-to-p conductor, which gives an unramified one. The discrete valuation of t is a e_p/b, so b divides e_p. Its prime-to-5 part must divide 4, and its prime-to-13 part must divide 12. Together these conditions imply b divides 4.

If b = 2 or 4, pick integers r,s with ar+bs=1. Then (t^r A^s)^(b/2) is a square root of A. But Q(i,√A) is not normal over Q: complex conjugation sends it to Q(i,√conj(A)), and these quadratic fields over Q(i) differ because A/conj(A) has odd valuation at the selected prime above 5. (Neither radicand is a square, by its own odd valuation.) Every subfield of an abelian Galois extension of Q is normal over Q. This is a contradiction.

## Uniform trace argument

More generally, consider a finite expression P(x) + Σ c_j ξ_j t_j, where P has coefficients in Q(i), c_j are Gaussian rationals, ξ_j are arbitrary roots of unity, and t_j^b = A_j^a with each A_j satisfying the radical exclusion just proved. At a reduced nonintegral x = a/b, take a cyclotomic field K containing i, the ξ_j and all b-th roots of unity. The field L obtained by adjoining all t_j is Galois over K, as the splitting field of the binomials. The Galois action on each t_j multiplies it by a b-th root of unity, and at least one automorphism acts nontrivially on each t_j because t_j is not in K. Thus each t_j has zero relative trace (one may apply that automorphism to the trace and factor out the corresponding K-scalar). A vanishing expression implies P(x)=0 by taking the relative trace. No claim is needed about independence of the radicals from each other.

For the hard preset, A_j = -4+7i, -4-7i, 8+i, 8-i, c_j = 4+i, 4-i, 34, 34, and P(x)=x. Each norm is 65, so at each split prime 5 and 13 exactly one of the two Gaussian valuations is 1 and the other is 0. Hence **no nonintegral rational index is a twisted zero**, independently of the choices of radicals and phases.

For integer indices n divisible by 17, reduce in any field containing the phases at a prime over the embedding i ≡ 4 mod 17. All A_j and all phases are units, even for negative powers. Only c_1 = 4+i is a unit; n and the other three coefficients reduce to zero. Thus no multiple of 17, including zero, is a twisted zero. All n ≤ -2 are excluded as well, since the magnitude of the twisted exponential sum is at most (2√17+68)·65^(n/2) < 2 ≤ |n|. This leaves n = -1 and positive n coprime to 17 as possibilities for arbitrary twists, without calling any such possibility a zero.

## Scope and next obstacle

This rules out all nonintegral rational anchors for this preset, even if the lifting prime or torsion twist is changed. It does not rule out irrational local roots, nor positive-integer zeros of the original sequence. In particular it does not improve the proven finite search bound or imply decidability for general recurrences. For the framework relating rational p-adic zeros and twists, see [Bacik, *Twisted Rational Zeros and Local-Global Principles*](https://arxiv.org/abs/2609.16392). The local ramification facts used above are covered in [MIT Number Theory I, Lecture 20](https://math.mit.edu/classes/18.785/2018fa/LectureNotes20.pdf).

Run `python3 -I check_skolem_all_twists.py` to reproduce the exact arithmetic constants. The field and trace arguments are proved above, not inferred from the checker.
