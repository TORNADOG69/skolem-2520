# Prime-factor obstruction for the order-6 Skolem sequence

This is a partial result, not a proof that the sequence has no zero. All the claims below are exact; no floating-point fit or probabilistic prime sampling is used. No novelty or peer-review claim is made.

Let X = -4+7i, Y = 8+i, V(n) = Re(X^n)+2 Re(Y^n) and u(n)=4V(n)+n. Indexing starts at u(0)=12. The starting point is public skolem-2520 commit d16e855853ec21b825c5eeaebd86f8f0c4899e16. The repository's three prime-factor notes were read; the user's separate report of a sieve through 3,000 was not used as a premise.

**Theorem, independent of the 10^2520 certificate.** If u(n)=0, then n has a prime factor greater than 10,000. For the primes through 10,000 the attached check finds at most 44 possible prime divisors besides 2 and 3; if 331 divides a zero index its exponent is 2, and each other allowed prime can occur only to exponent 1. This restriction is unconditional for indices of any size.

### Reproduce

With Python 3.9 or newer and no third-party packages, run `python check_skolem_200000_smooth.py` for the strongest bound. The lower bound `python check_skolem_10000_smooth.py` is independently certified by a different final step (meet-in-the-middle products), with more memory use. Run scripts normally, without `python -O`, since they use assertions. The archived original public verifier is included for comparison; the strongest bound does not import it.

## 1. Local reduction

As in the repo's 2026-12-08 note, a zero must satisfy n=228 (mod 1008). For a self-contained check, use the joint period 1008 modulo 16, 9 and 7 and verify that the unique surviving residue is 228. This gives n=12m with m coprime to 6. The mod-5 and mod-13 filters below exclude 5 and 13 as factors of n; 7 is excluded by the base residue.

For p odd with p not dividing 65, and even n, put A_n=X^n/65^(n/2), B_n=Y^n/65^(n/2) in the Gaussian ring modulo powers of p. Both have Gaussian norm 1. Over a split prime p≡1 mod 4, the Gaussian algebra modulo p is F_p × F_p and the norm-one group has order D=p−1. Over an inert prime p≡3 mod 4 it is F_(p²) and the norm-one group has order D=p+1. Thus A_n and B_n are periodic in even n modulo 2D; the condition V(n)=0 modulo p needs only this short period, even at inert primes. This reduces the branch sweep from quadratic to linear in p.

If p|n and u(n)=0, combine n=228 (mod 1008), n=0 (mod p) and a surviving power residue mod 2D into a class r mod L by CRT. Apply auxiliary q filters: solve u(n)=0 modulo q in a full admissible period T=lcm(1008,q,P_q), with P_q=q−1 at split q and q²−1 at inert q; at q=5 or 13 start a period later so nonunit components have already become zero mod q. Reject when the class r mod gcd(L,T) does not meet the mod-q root set. Pairwise compatibility with these filters is only necessary; no sufficiency is assumed.

## 2. Lift or exclude the entire prime branch

Write n=p^a c, p∤c. The binomial theorem lifts (X²/65)^D=(Y²/65)^D=1 (mod p) to the same identities modulo p^(a+1) after raising to p^a. Consequently A_n, B_n have D-th power 1 mod p^(a+1), and for n in one branch with p^a|n their residues modulo p^(a+1) depend only on n modulo 2D: the difference of two eligible indices is a multiple of 2D p^a. A scalar power of 65 is a unit, so this comparison preserves whether V is zero and its valuation through a+1.

**Exact cancellation certificate.** Exclude the branch outright if (i) both normalized phases have real part zero mod p, or (ii) A_n=ε=±1 mod p and Re(B_n)=−ε/2 mod p. In case (i), each phase reduces to ±i and is a root of Z^D−1 in the Gaussian ring modulo p^(a+1). That polynomial has unique lifts among roots with the same mod-p residue, since D is invertible mod p. Hence both phases equal their respective ±i exactly modulo p^(a+1). In case (ii), the norm-one identity gives B_n²+ε B_n+1=0 mod p; over either field component its roots have order 3 if ε=1, or 6 if ε=−1. For p>3 these orders divide D, so the roots lift uniquely to corresponding roots of the same quadratic, and those lifts are roots of Z^D−1. A_n also lifts to ε. Therefore Re(A_n)+2 Re(B_n)=0 mod p^(a+1) in either case. Hence V(n) has valuation >a, while n does not, an impossibility for u(n)=0. This covers all a without truncating a long string of zero residues.

For each other branch, check successive a=1,2,… using a CRT representative r_a with n≡r (mod L) and p^a|n. When V(r_a) has valuation exactly a modulo p^(a+1), no exponent >a can occur: for n with p^(a+1)|n, V(n) shares that valuation by the same period identity. Exponents <a already failed because there V(n) was divisible by p^(e+1) for purported exponent e. The script checks termination of every nonexcluded branch within its explicit range; it does not assume an arbitrary branch terminates.

## 3. Exclude all subsets in the smooth case

For q=5,13,17,29,73,113, each auxiliary check gives exactly one class once n≡228 mod 1008 is imposed. Combining by CRT gives n≡160201235604 mod 266453918640. If n≡r mod L at some lift step with v_17(L)=e−1, X^L=Y^L=1 mod 17^e; therefore u(r+kL)≡u(r)+kL mod 17^e. Exactly one k mod 17 qualifies. Lift through e=7 and divide by 12 to obtain:

    m ≡ 282769571563226767 (mod 535962487207782180).

If a zero index were 10,000-smooth, m would be the product of some subset of the 44 permitted prime powers, one choice per prime because each permitted exponent is fixed. All 44 powers are units modulo the displayed modulus. Split them into two groups of 22. Enumerate left products and, on the right, products of the modular inverses. A match would be a left product equal to the target residue times an inverse right product. Exact integer computation finds zero matches. This rules out every 10,000-smooth index at once, without computing any sequence term up to a search cutoff.

## 4. Stronger smoothness cutoff: 200,000

The same normalized sieve through 200,000 returns 555 candidate primes besides 2 and 3. Only 331 has a permitted exponent above 1 (exactly 2). Thus every putative 200,000-smooth zero is bounded by P=12 times the product of the 555 allowed prime powers. P has 2,656 digits. Instead of trying 2^555 subsets, reuse the exact 17-adic size-exclusion argument at the larger precision needed by P.

Modulo 16 the only admissible n is 4, so write n=16k+4. Let G(k)=4k+1+V(16k+4). The identities X^16=Y^16=1 mod 17 give, by binomial lifting, X^(16·17^j)=Y^(16·17^j)=1 mod 17^(j+1). Therefore G(k+t·17^j) ≡ G(k)+4t·17^j mod 17^(j+1), and since 4 is a unit there is exactly one surviving base-17 residue for k at each precision. The enlarged checker picks a modulus 17^K such that 16·17^K>P, computes the unique least surviving nonnegative n, and checks that it is also greater than P. This excludes all zeros with every prime factor at most 200,000. This stronger statement uses a fresh finite check, not a run through all indices less than P.

## 5. Limit of the result

This does not bound n for general prime support. At p=17 the derivative of the linear part is a unit on the admissible progression; exactly one next digit lifts at every precision. A 17-adic root existing does not mean that root is an ordinary nonnegative integer, but additional powers of 17 alone cannot kill that branch. Skolem–Mahler–Lech gives finiteness of zeros for this nondegenerate sequence, not an effective last index. Classical equal-modulus obstruction: the four dominant roots all have modulus sqrt(65), and at the places over 5 or 13 the two Gaussian unit roots and the repeated root 1 remain dominant. The factorization X=−(2−i)(3−2i), Y=(2−i)(3+2i) and their conjugates gives distinct supports at the four split Gaussian primes above 5 and 13, so no ratio of the four distinct dominant roots is a root of unity. The modulus separates each from 1. In particular, do not apply a theorem for simple recurrences (the repeated root 1 is present) or infer a finite size bound from these local checks.

Primary references: Bacik et al., survey §8.3, https://people.mpi-sws.org/~joel/publications/skolem_and_positivity_survey26.pdf#page=43 ; Bacik et al., On the p-adic Skolem Problem, https://drops.dagstuhl.de/storage/00lipics/lipics-vol364-stacs2026/html/LIPIcs.STACS.2026.8/LIPIcs.STACS.2026.8.html ; Luca, Ouaknine and Worrell, https://arxiv.org/abs/2607.15510 (general size exclusion there is conditional on stronger prime-gap assumptions).

## 6. An explicit bound on every permitted prime exponent

The lifting argument also gives a noncomputational bound for an arbitrary p>3, p∤65. Let D=p−1 for split p and D=p+1 for inert p, and let ζ,η be the unique lifts of the normalized phases A_n,B_n to D-th roots of unity. Embed K=Q(μ_D) into the corresponding unramified p-adic extension (for a split Gaussian prime choose either component). Write C=ζ+ζ⁻¹+2η+2η⁻¹. If a=v_p(n)≥1 at a zero, then 2V(n)/65^(n/2) and C are congruent mod p^(a+1); consequently a=v_𝔭(C), where valuations are normalized by v_𝔭(p)=1. In particular C≠0. For every embedding of K into C, |σ(C)|≤6, so the nonzero integer |N_K/Q(C)|≤6^φ(D). Since p∤D, the prime ideal has residue degree f=ord_D(p), namely 1 at split primes and 2 at inert primes p>3. Therefore

    p^(f a) ≤ |N_K/Q(C)| ≤ 6^φ(D).

Thus a≤φ(D)log(6)/(f log(p)). The exact finite sieve only needs modular arithmetic; the norm inequality ensures a theoretical stopping bound for arbitrary eligible branches even beyond the tested range.

In fact the zero cases for C are precisely the phase pairs used in §2. If C=0 then (ζ²+1)/2=−ζ(η+η⁻¹) is an algebraic integer. Every complex conjugate of (ζ²+1)/2 has absolute value at most 1. If it is nonzero then its norm is a nonzero integer, so every conjugate has absolute value 1; equality in the triangle inequality gives ζ²=1. Then η+η⁻¹=−ζ. If (ζ²+1)/2=0 then ζ²=−1 and η²=−1. Conversely these phase pairs do give C=0. This classification is why the all-valuation rejection is justified rather than an inference from many vanishing modular digits.

