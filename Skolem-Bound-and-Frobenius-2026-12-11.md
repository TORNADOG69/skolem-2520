# Eq. (13): a larger zero-free range, and a Frobenius restriction

Date: 2026-12-11. Sequence (Eq. 13, §8.3 of the Skolem and Positivity survey):

u(n) = 4 Re((-4+7i)^n) + 8 Re((8+i)^n) + n,  u = 12, 49, 374, 6003, ...

Write X = -4+7i, Y = 8+i, V(n) = Re X^n + 2 Re Y^n, so u = 4V + n. Earlier notes show that
a zero must have n = 16k+4 and that k is then the unique 17-adic root kappa of
F(k) = 4k+1 + Re A^(4k+1) + 2 Re B^(4k+1), where A = X^4 and B = Y^4.

Labels: **proved** means a complete argument (an exact integer computation counts);
**checked** means verified numerically over a stated range; **heuristic** means neither.

## 1. No zero below 10^24607 (proved, by exact computation)

Because A^4 = B^4 = 1 mod 17, we have F(k + 17^j t) = F(k) + 4·17^j t mod 17^(j+1).
So F has exactly one root mod 17, and each root mod 17^j lifts to exactly one root
mod 17^(j+1). Hence the zeros n >= 0 all lie in one class n = 16 k_P + 4 mod 16·17^P,
where k_P in [0, 17^P) is the root mod 17^P. If 16 k_P + 4 > 10^D there is no zero
with 0 <= n <= 10^D.

`bound_checks.py bound P` computes k_P by Newton steps (precision doubling), asserts
the derivative is 4 mod 17 at every step, and re-checks F(k_P) = 0 mod 17^P by a
fresh substitution at the end.

| P | smallest possible zero has | no zero for | sha256 of that n | time |
|---|---|---|---|---|
| 2100 | 2585 digits | n <= 10^2584 | b9f94e8d265726e9... (matches expected-output.txt) | 9 s |
| 10000 | 12306 digits | n <= 10^12305 | 3b13b8e317cc2a8e... | about 4 min |
| 20000 | 24608 digits | n <= 10^24607 | 53c5405b029c01c0... | about 18 min |

The P = 2100 row reproduces the repo's existing certificate exactly (same n, same
hash), so the two programs agree. The old note stated 10^2520 because it fixed the
target in advance; the same residue in fact certifies 10^2584.

This only moves the wall. A finite bound of this kind can never become a proof,
because kappa is a 17-adic integer and nothing here says whether it is an ordinary one.

## 2. A Frobenius restriction (proved, with one checked range)

**Lemma.** Let P be an odd prime and n = qP + r with q >= 1, r >= 0. Then u(n) = T mod P, where

- if P = 1 mod 4: T = 4 Re X^(q+r) + 8 Re Y^(q+r) + r = u(q+r) - q,
- if P = 3 mod 4: T = 4 Re(conj(X)^q X^r) + 8 Re(conj(Y)^q Y^r) + r.

*Proof.* In Z[i]/(P) the Frobenius z -> z^P is the identity when P splits (P = 1 mod 4)
and complex conjugation when P is inert (P = 3 mod 4). So X^(qP) = X^q or conj(X)^q
mod P, the same for Y, and n = r mod P. (Checked on 5000 random cases in the script.)

Since |X|^2 = |Y|^2 = 65, in every case |T| <= 12·65^(s/2) + s with s = q + r.

**When T is not zero.** With conj(X)X = 65 the inert case becomes 65^q·4V(r-q) + r
(q <= r) or 65^r·4V(q-r) + r (q > r). So T = 0 forces one of: V(d) = 0;
1 <= u(s) <= s; 260 V(d) = -(1+d); 4·65^2 V(d) = -(2+d). The script checks none of
these happens for d, s <= 15000 (checked).

**Corollary.** Suppose u(n) = 0. Take s <= 15000 with 12·65^(s/2) + s < (n-s)/s. Then for
every 1 <= q <= s, the number (n - (s-q))/q is not an odd prime. (A prime P there
would divide T, but 0 < |T| < P.)

For n near 10^12305 this covers every s up to about 13570, i.e. about 0.479 ln n.
In words: a zero has to sit just after a stretch with no primes, and the same must
hold for n/2, n/3, ... at shrinking scales.

**How strong is it? (checked, heuristic reading)** Among random n = 228 mod 1008 of
D+1 digits, the fraction passing the corollary was:

| D | 20 | 40 | 80 | 160 |
|---|---|---|---|---|
| survive | 103/400 | 84/400 | 58/400 | 17/150 |

The fraction falls, but slowly, roughly like a small power of 1/log n. So this is a
genuine sieve, but it cannot bound the zero by itself. Turning it into a bound needs
control of primes in short intervals, which is exactly the conjecture
(a Cramér–Granville-type gap bound) that Luca, Ouaknine and Worrell assume in
"Conjectural Decidability of the Skolem Problem" (arXiv 2607.15510). Their argument
uses the same Frobenius step with m up to n^(1/4) and norms in place of absolute values.

## 3. Routes tried in this round that do not give a size bound

- Covering congruences: dead, since u has zeros mod every m (survey Prop. 53).
- Baker-type lower bounds: dead as stated, since the dominant part
  65^(n/2)(12 cos a cos b + 4 sin a sin b) vanishes on the curve tan a · tan b = -3,
  so there is no single dominant root to separate.
- 5-adic and 13-adic super-approximation (from the companion valuation note): equivalent
  in strength to the 17-adic finite bound above.
- Prime-factor sieve: about 6% of primes below 3000 survive; no bound.
- Subspace theorem / Skolem–Mahler–Lech: finiteness only, not effective.
- Frobenius at small m: Section 2; needs a prime-gap conjecture.

## Reproduce

```
python3 bound_checks.py frobenius        # PASS in a few seconds
python3 bound_checks.py bound 2100       # 9 s, hash matches expected-output.txt
python3 bound_checks.py bound 10000      # a few minutes with gmpy2
python3 bound_checks.py bound 20000      # about 18 minutes with gmpy2
python3 bound_checks.py density          # slow; the table in Section 2
```

Stdlib only; gmpy2 is used for speed when present.

Written with AI assistance (Claude). Every claim above carries its label; please check
before citing.
