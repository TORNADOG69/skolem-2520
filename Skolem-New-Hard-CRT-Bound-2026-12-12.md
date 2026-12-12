# New hard preset: a zero is pinned at every prime, so none lies below 10^4341328

Preset (SKOLEM tool, "New Hard order-6"): u(n) = n + 2Re((4+i)X^n) + 68Re(Y^n), X = -4+7i, Y = 8+i,
terms 76, 499, 4134, 37393, 228720, 1799543. Earlier work: PR 7 (mod-48 gate, one 17-adic candidate, no zero below 10^1200),
PR 8 (zero iff that 17-adic number is a nonnegative integer), PR 9, PR #10, PR #11 (5 and 13 decide it).

PR 7 already notes that every modulus m divides u(n) for infinitely many n, so no congruence alone can prove the preset zero-free.
This note turns the same fact around: because the local zero is unique at every prime, a zero's residue is forced
at every prime at once, and the Chinese remainder theorem pushes the size bound from 10^1200 to 10^4341328.

## Proved

**Lemma 1 (prime 2).** v2(X^4 - 1) = 4, v2(Y^4 - 1) = 5, v2(X^16 - 1) = 6, v2(Y^16 - 1) = 7. So u mod 16 has period 16 and vanishes
only for n = 4 mod 16. For n = 4 + 16m and n' = 4 + 16m', the exponential part of u(n) - u(n') has 2-adic valuation at least
7 + v2(m - m'), while n - n' = 16(m - m'). Hence v2(u(n) - u(n')) = 4 + v2(m - m'): the map m -> u(4 + 16m) is a dilation of Z_2,
and since u(4) = 228720 = 0 mod 16 it has exactly one zero. Call it nu_2.

**Lemma 2 (odd p, not 5 or 13).** X and Y are p-units. Let g = p - 1 if p = 1 mod 4 and g = p^2 - 1 if p = 3 mod 4, so X^g = Y^g = 1 mod p.
If n = n' mod g, then X^n - X^{n'} = X^{n'}(X^{g d} - 1) with n - n' = g d, and v_p(X^{gd} - 1) >= 1 + v_p(d) (p odd).
The coefficients 2, 4+i, 68 are integral, and v_p(g) = 0, so v_p(u(n) - u(n')) = v_p(n - n').
So on each residue class mod g, u has exactly one p-adic zero.

**Lemma 3 (p = 5, 13).** By PR #11, u(n) = H_p(n) mod p^n, where H_p has p-unit bases of order dividing p - 1.
The same argument gives v_p(H_p(n) - H_p(n')) = v_p(n - n') on a class mod p - 1, with the zeros zeta5 (n = 0 mod 4) and zeta13 (n = 4 mod 12).

**Theorem D.** Suppose u(n) = 0 with n >= 64. Then for every prime p, n mod p^e is forced:
by induction over primes in increasing order, n mod g_p is fixed by the smaller primes dividing g_p
(all prime factors of p - 1 and p + 1 are below p). Lemmas 1-3 then fix n mod p^e uniquely (for 5 and 13 this needs n >= e, which holds).
So n = c mod Q, where Q is the product of the prime powers used and c is the CRT residue. In particular no zero lies in [0, c).

Small n: u(n) != 0 for 0 <= n < 64 by exact computation.

## Computer-checked

- With every prime below 10^6 (prime powers up to 10^6 for p < 1000): log10 Q = 434114.943, log10 c = 434114.782.
  So the preset has no zero below 10^434114. sha256 of the decimal c: 87629e2deeff8cb37e7d7da4b10c5ccdc74ec5f6cae3c12d3dfd0d6c1df1eb50.
- Primes below 10^6 that can divide a zero: only 2 (exactly 2^2), 37, 173, 11813. A zero's 3, 5, 13, 17 parts are all trivial.
- The local zeros at 5 and 13 match PR #11's zeta5 mod 5^30 and zeta13 mod 13^20.
- Independent check: u(c) = 0 mod p^e at 100 sampled prime powers, computed straight from the definition.
- The dilation lemma is spot-checked at odd primes up to 103.
- With every prime below 10^7 (same prime-power rule): log10 Q = 4341329.999, log10 c = 4341328.928, so no zero below 10^4341328.
  sha256 of the decimal c: 8e06c934ca86841a745fdefa741cef4c64af50f4204866bcf6b25faeef426169. Primes below 10^7 that can divide a zero: 2, 37, 173, 11813, 6275053. Run time about 95 s.

## Still a guess

- That the preset has no zero at all. Nothing here touches that. The bound only grows with the number of primes used, and any
  proof still needs to show the profinite zero is not an ordinary integer (PR 8's 17-adic question, or PR #11's two-prime question).
- Heuristically a random residue c is never small, so pushing P further gives about P / 2.3 digits of bound, never a proof.

## Reproduce

    python3 -I check_skolem_new_hard_crt_bound.py          # primes below 10^6, about 10 s, needs gmpy2
    python3 -I check_skolem_new_hard_crt_bound.py 10000000 # primes below 10^7
