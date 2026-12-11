# A first certificate for the SKOLEM tool's new hard order-six example

The [SKOLEM tool](https://skolem.mpi-sws.org/) gives a new hard preset with initial terms 76, 499, 4134, 37393, 228720, 1799543 and recurrence coefficients (10, -19, 532, -5267, 8970, -4225), in decreasing shift order. The site's exponential-polynomial preset is

    u(n) = n + 2 Re((4+i) X^n) + 68 Re(Y^n),
    X = -4+7i, Y = 8+i.

This uses the same characteristic roots as the former hard example, but an asymmetric first pair of coefficients. It is supplied by an independent source, not constructed to fit PR #6. This note establishes a finite exclusion, at most one nonnegative zero, and a limitation of the existing proof methods. It does not settle the unbounded problem.

## Any zero has n = 4 mod 48

The power sum is even, so n is even. For even n, X ≡ i modulo 2 gives X^n ≡ 1 modulo 2, and therefore Re((4+i)X^n) is even. The second term is already divisible by 4, so a zero requires n = 4k. Directly X^4 ≡ Y^4 ≡ 17 modulo 24 in the Gaussian ring. Hence u(4k) ≡ 4k + 76·17^k modulo 48. For even k the congruence would require k ≡ 5 modulo 12, impossible for that parity; for odd k it requires k ≡ 1 modulo 12. This gives n ≡ 4 modulo 48, not the class 36 modulo 48 in the former example.

The old identity v_23(u(n)) = v_23(n) fails even inside this new class: n=580 gives u(n) ≡ 0 modulo 23 while n is a unit, and n=1012 gives u(n) ≡ 6 modulo 23 while n is divisible by 23.

## At most one zero; exact exclusion up to 10^1200

Let F(k) = u(4+48k). Both Gaussian roots to the 48th power are 1 modulo 17, so F(k) ≡ 2+48k modulo 17 and k ≡ 12 modulo 17 is its unique zero class. For j≥1, changes of k by multiples of 17^j leave the Gaussian-power terms unchanged modulo 17^(j+1), whereas the linear term adds 48 times the change. Thus each zero class lifts uniquely to the next power. Two different nonnegative zeros of u would have a difference divisible by every power of 17, so at most one exists.

For a fast exact certificate put q=17^j. For either Z=X^48 or Z=Y^48, write Z^q=1+d where d is divisible by 17^(j+1). For nonnegative h, (1+d)^h ≡ 1+hd modulo q² by the binomial expansion. Consequently

    F(k+hq) ≡ F(k)+h(F(k+q)−F(k)) (mod q²).

If F(k) is 0 modulo q, the coefficient (F(k+q)−F(k))/q is a unit modulo q since it is congruent to 48 modulo 17. This supplies one division and inverse modulo q to obtain the unique lift k modulo q². Iterating from k=12 yields the least nonnegative candidate n=r modulo 48·17^1024. The exact checker gives a 1,262-digit r starting 355670524770912982720951; its decimal SHA-256 is d458718ca2d765fb2a2b36bd7a78fc6eee3f7542fc9fbd203273dd78d6b41771. In particular r>10^1200. This is a finite certificate, not an estimate that excludes the remaining candidate.

## Why a finite sweep of moduli cannot settle this case

The argument in [PR #6](https://github.com/TORNADOG69/skolem-2520/pull/6) for one eventual modular zero class on each closed modulus extends from multiples of 4 of real parts to arbitrary terms 2 Re(cZ^n), where c is a Gaussian integer and Z has odd norm. Odd primes are unchanged. At 2 the factor 2 suffices for the first lift (mod 2), and Z² ≡ 1 modulo 2 supplies the next lift (mod 4). Subsequent lifts use Z^4 ≡ 1 modulo 8 as before. Thus every modulus m has infinitely many n with u(n) ≡ 0 modulo m, so no collection of purely modular exclusions can rule out all n. The obstacle is showing that the single 17-adic candidate on the eligible branch is not a nonnegative integer (or exhibiting it).

Reproduce: python3 -I check_skolem_solver_new_hard.py
