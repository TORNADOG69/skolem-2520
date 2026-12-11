# A profinite obstruction to finite rational valuation covers

11 December 2026. Follow-up to the [polynomial criterion](https://github.com/TORNADOG69/skolem-2520/pull/4). We treat arbitrary integer recurrences, including nonreversible ones. This is an exact criterion for one proof method, not a decision procedure for the Skolem problem.

## Certificate and obstruction

Let u(n)=ℓ A^n v be a zero-free sequence on the nonnegative integers, with A an integer d×d matrix (d≥1) and ℓ,v integral. A *finite rational valuation cover* consists of an explicitly checked finite prefix and a finite cover of the remaining indices by congruence classes. On each class beyond the prefix, for some prime p, either v_p(u(n)) is bounded above or it equals c+h v_p(n−r), with c integral, h a positive integer and r rational but not an index in that part of the class. The hypotheses concern those exact types of certificates, not other methods of ruling out zeros. Write v_p(0)=∞.

For each p let F_p be the unit-part interpolation defined below on the profinite integers Ẑ. It is continuous and has a p-adic analytic branch on each congruence class modulo T_p. Call α∈Ẑ an obstruction if, for every prime p, F_p(α)=0 and either the relevant branch is identically zero or its zero at α_p is irrational (not in Q). Here α_p denotes the Z_p coordinate. The branch itself depends on α modulo T_p, potentially a condition at several primes.

**Theorem.** A finite rational valuation cover exists if and only if there is no such α. The criterion requires one compatible profinite index, not a separate choice of a full branch at each prime.

## Constructing F_p

On (Z/p^k)^d, the images and kernels of the powers of A stabilize. On the stable image the map is a bijection; the stable kernel intersects it trivially, and the cardinalities multiply to p^(kd). Thus they form a direct sum. A sufficiently large power of A with exponent divisible by the order of the restriction on the stable image is the projector onto that image. Using a common exponent on adjacent levels shows that these projectors commute with reduction. Their inverse limit is an idempotent P commuting with A. The summands U=im(P), N=ker(P) over Z_p are free. A_U is invertible and A_N modulo p is nilpotent of index at most d. Therefore

    u(n) = ℓ A_U^n Pv + R_p(n),   v_p(R_p(n)) ≥ floor(n/d).

Choose T_p>0 with A_U^T_p ≡ I mod p (mod 4 when p=2); set T_p=1 if U=0. For α≡a mod T_p, 0≤a<T_p, define

    F_p(α) = ℓ A_U^a exp( ((α_p−a)/T_p) log(A_U^T_p) ) Pv.

The argument (α_p−a)/T_p lies in Z_p by the residue condition. The matrix logarithm and exponential converge on the stated domains and interpolate integer powers. Thus F_p is continuous and p-adic analytic in the coordinate on the branch; v_p(u(n)−F_p(n))≥floor(n/d). No inverse of the original A is needed.

## Proof of the criterion

At a nonobstructing α, choose p with either F_p(α)≠0 or a rational zero α_p=r on a nonzero analytic branch. In the first case, v_p(F_p) is constant on a sufficiently small congruence neighborhood and the residual estimate gives that same valuation for all sufficiently large n in it. In the second case, the analytic branch has finite order h≥1 at r (by the p-adic identity theorem), and factors as (x−r)^h g(x) with g(r)≠0. Its valuation is c+h v_p(n−r) on a small congruence neighborhood. For r=a/b in lowest terms and n≠r,

    v_p(n−r) ≤ log_p(|b| n+|a|)−v_p(b),

because bn−a is a nonzero integer. The stable remainder, whose valuation grows at least linearly, cannot change this logarithmically bounded valuation beyond a finite threshold. Move r itself into the finite prefix if it is a nonnegative integer. If there are no obstructions, compactness of Ẑ gives a finite congruence subcover; use the largest of its thresholds. This is an existence argument, not a procedure to find or verify the finite cover automatically.

Conversely, the congruence classes in any such cover also cover Ẑ, since their finite union is closed and contains a dense tail. If an obstructing α lies in one of these classes, approximate it by arbitrarily large n in the class. At the clause's prime p, continuity and the residual bound imply v_p(u(n))→∞. This contradicts a bounded clause. An anchor clause forces α_p=r, since v_p(n−r) would otherwise stabilize. Rationality of r then forces the branch to be identically zero. Intersect the certificate class with the branch class modulo T_p. This nonempty intersection allows an entire p-adic ball of coordinates. Choose any different coordinate in that ball and keep the other coordinates fixed. Along arbitrarily large approximating n in the intersection, the anchor valuation is eventually constant while v_p(u(n))≥floor(n/d). That also contradicts the clause.

## Checks and examples

1. For u(n)=3n+1+2^n, the unit interpolation at 2 is 3x+1. For n≥4 the positive integer 3n+1 is smaller than 2^n, so v₂(u(n))=v₂(n+1/3). This exact anchor identity fails at n=0 and n=1; omitting the finite prefix would be wrong for this identity.
2. An identically zero branch is possible even when the sequence is positive: for u(n)=1+(−1)^n+2^n at p=2, the odd branch of the unit interpolation is identically zero, but v₂(u(n))=n there. No bounded or rational-anchor clause at 2 covers a tail subprogression in that branch. This does not exclude using another prime.
3. Let Q(x)=(x³−19)(x²+x+1) and L_n be the Lucas sequence 2,1,3,4,7,… . Then Q(n+3)L_n is positive. Its minimal characteristic polynomial is (z²−z−1)^6 by the independence of the two distinct quadratic exponentials with degree-five polynomial coefficients. It is a reversible, exponentially growing example. For p≡1 mod 3, lift a primitive cube root of unity to get a root of the quadratic; for p≡2 mod 3, the cube map in F_p is bijective and a cube root of 19 lifts since p≠3,19. At p=3 take x=7, with v₃(x³−19)=4>2v₃(3x²)=2. None of the roots is rational. Choosing such a root b_p for each p gives one α with α_p=b_p−3. At every prime F_p(α)=0 because the polynomial factor vanishes, regardless of the branch of the Lucas factor. This inherits the classical polynomial obstruction; it does not produce one for simple recurrences.
4. For 2^n Q(n+3)L_n the same α is obstructing, using the roots at odd primes and the identically zero unit part at 2. This nonreversible example shows why the theorem must include identically zero branches.

Run `python3 -I check_skolem_profinite_covers_20261211.py`. It checks the finite-prefix examples and constructs exactly compatible large-index modular witnesses. These finite checks illustrate, rather than establish, the all-prime theorem.

References: [Berend–Bilu](https://doi.org/10.1090/S0002-9939-96-03210-8) for the classical polynomial; [Bacik et al., On the p-adic Skolem Problem](https://drops.dagstuhl.de/entities/document/10.4230/LIPIcs.STACS.2026.8) for the analytic background; [Bacik, Twisted Rational Zeros and Local-Global Principles](https://arxiv.org/abs/2609.16392) for related local–global criteria. No conjectures from those results are assumed here.
