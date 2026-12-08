# A zero index needs at least four distinct prime factors

2026-12-08. This working note is independent of the finite 10^2520 exclusion in [v1.0](https://github.com/TORNADOG69/skolem-2520/releases/tag/v1.0). The archived release and DOI are unchanged. The sequence and zero-based indexing are those of [Equation (13), §8.3 of the survey](https://people.mpi-sws.org/~joel/publications/skolem_and_positivity_survey26.pdf#page=43).

Let V(n) = Re((-4+7i)^n) + 2 Re((8+i)^n), so u(n) = 4V(n)+n. If u(n)=0, then v₂(n)=2, v₃(n)=1, and n has at least two further distinct prime divisors. This excludes all n=12p^a with p an odd prime other than 3 and a≥1, regardless of size. It does not rule out every zero.

## Local restrictions

As in the README, modulo 4 and then modulo 16 we get n=16k+4. Put A=(-4+7i)^4=-2047+3696i and B=(8+i)^4=3713+2016i. Then V(n)=Re(A(A^4)^k)+2Re(B(B^4)^k).

Modulo 9, A=5+6i, B=5, A^4=1+3(1+i), B^4=1+3. The binomial theorem gives V(n)≡(5−3k)+2(5+15k)≡6 mod 9. Thus u(n)=0 forces n≡3 mod 9. Together with n≡4 mod 16 this gives n≡84 mod 144. In particular n=12m with m≡7 mod 12, and n is not divisible by 8 or 9.

Modulo 7, A=4, B=3 and A^4=B^4=4, so V(n)≡3·4^k. Since n≡3 mod 9 implies k≡2 mod 3, this gives V(n)≡6 mod 7 and n≡4 mod 7 for a zero.

## Exclude a single prime in m

The case m=1 is incompatible with m≡7 mod 12. Suppose m=p^a for a prime p and integer a≥1. Since m≡7 mod 12, p is neither 2 nor 3. In the Gaussian integer ring modulo p, taking the pth power sends x+iy to x+i^p y, so the real part is unchanged for odd p. Applying this a times shows V(12p^a)≡V(12) mod p. A zero then forces p to divide V(12). Exact multiplication and trial division give

    V(12) = 87,145,337,859 = 3 × 23 × 337 × 3,747,703.

The powers of 23 and 337 are always 1 or 11 mod 12, so neither can have p^a≡7 mod 12. The last candidate 3,747,703 is 1 mod 7, so n=12p^a≡5 mod 7, contradicting n≡4 mod 7. Therefore m has at least two distinct prime divisors, both different from 2 and 3, as claimed.

## Reproduce the arithmetic

	from math import isqrt
	def mul(x, y):
	    a,b = x
	    c,d = y
	    return a*c-b*d, a*d+b*c
	def powz(z,n):
	    out=(1,0)
	    for _ in range(n):
	        out=mul(out,z)
	    return out
	A=powz((-4,7),4); B=powz((8,1),4)
	def modz(z,q): return tuple(v%q for v in z)
	assert [modz(z,9) for z in (A,B,powz(A,4),powz(B,4))]==[(5,6),(5,0),(4,3),(4,0)]
	assert [modz(z,7) for z in (A,B,powz(A,4),powz(B,4))]==[(4,0),(3,0),(4,0),(4,0)]
	assert powz(A,3)[0]+2*powz(B,3)[0]==87145337859==3*23*337*3747703
	assert all(all(p%d for d in range(2,isqrt(p)+1)) for p in (3,23,337,3747703))
	assert (23%12,337%12,3747703%7)==(11,1,1)
	print('PASS')

AI assistance was used in deriving and checking this note. It is a new necessary condition for this sequence, not an independently reviewed claim of novelty or a solution of the general Skolem problem.
