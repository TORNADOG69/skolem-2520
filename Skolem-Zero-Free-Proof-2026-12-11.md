# Eq. (13) has no zero

Date: 2026-12-11. Sequence (Eq. 8 in §4.3 and Eq. 13 in §8.3 of Bacik, Karimov, Luca,
Nieuwveld, Ouaknine, Purser and Worrell, *A Survey of the Skolem and Positivity Problems
for Linear Recurrence Sequences*):

u(n) = 2(-4+7i)^n + 2(-4-7i)^n + 4(8+i)^n + 4(8-i)^n + n = 4 Re X^n + 8 Re Y^n + n,

with X = -4+7i, Y = 8+i, so u = 12, 49, 374, 6003, ... The survey says it has zeros modulo
every m >= 2 and that whether it is zero-free on N is open.

**Theorem.** u(n) != 0 for every integer n >= 0.

The argument is short. It uses one finite congruence computation and one 23-adic step.
`prove_zero_free.py` checks every computational input. Please have it checked by someone in
the field before making any public claim.

## Step 1: a zero is divisible by 23 (finite computation)

u satisfies the integer recurrence with characteristic polynomial
(x^2+8x+65)(x^2-16x+65)(x-1)^2 = x^6 - 10x^5 + 19x^4 - 532x^3 + 5267x^2 - 8970x + 4225.

Let M = 1,275,120 = 2^4 · 3^2 · 5 · 7 · 11 · 23. Running the recurrence mod M, the six-term
state at n = 1 equals the state at n = 1 + M. So u mod M is periodic with period M from
n = 1 on. Within one period, u(n) = 0 mod M only for n = 753204 mod M. (u(0) = 12 is not
zero.)

So a zero n satisfies n = 753204 mod M. In particular **23 divides n**, and n = 36 mod 48.
In fact the smaller modulus 1104 = 48 · 23 already suffices. Mod 1104, u is periodic from n = 1
with period dividing 255,024, and every zero mod 1104 in a period has 23 | n and n = 36 mod 48
(the script checks this too). Mod 23 alone or mod 16 · 23 alone does not force it.

## Step 2: if 23 | n and n = 36 mod 48, then u(n) != 0 (proof)

23 is inert in Z[i], so Z[i]/(23^k) is a local ring with residue field F_529, and 65 is a
unit there. Put A = X^2/65 and B = Y^2/65. Both have norm 1. The norm-one subgroup of F_529^*
has order 24, and direct computation gives

A^24 = B^24 = 1 mod 23,    A^18 = B^18 = i mod 23.

Let a = v_23(n) >= 1 and e = n/2. Then 23^a | e, and e = 18 mod 24.

- From A^24 = 1 mod 23, the binomial theorem gives A^(24·23^a) = 1 mod 23^(a+1). Therefore
  (A^e)^24 = (A^(24·23^a))^(e/23^a) = 1 mod 23^(a+1).
- A^e = A^18 = i mod 23, because e = 18 mod 24.
- Write A^e = i(1+y) with 23 | y. Since i^24 = 1, (1+y)^24 = 1 mod 23^(a+1). If v_23(y) = b <= a,
  then (1+y)^24 - 1 = 24y + (terms of valuation >= 2b) would have valuation exactly b, which
  is impossible. So y = 0 mod 23^(a+1), that is, **A^e = i mod 23^(a+1)**. The same holds for B.

Hence X^n = 65^e A^e = 65^e · i and Y^n = 65^e · i mod 23^(a+1). So Re X^n and Re Y^n are both
0 mod 23^(a+1), and

u(n) = 4 Re X^n + 8 Re Y^n + n = n mod 23^(a+1).

Since v_23(n) = a, it follows that v_23(u(n)) = a, which is finite. So u(n) != 0.

Steps 1 and 2 together rule out every n >= 0. ∎

## How this fits with what was known

- *Zeros mod every m (survey Prop. 53).* This is consistent: mod 23^K the solutions are the
  n with 23^K | n. They come from the 23-adic point n = 0 in the class n = 36 mod 48, where the
  23-adic interpolation of u vanishes even though u(0) = 12. No positive integer reaches it.
- *The 17-adic root and the finite bounds.* Those were necessary conditions on a zero. The
  unique 17-adic root kappa simply is not an ordinary integer.
- *Exclude-23 note (2026-12-10).* That note already showed 23 never divides a zero. Step 1
  shows a zero would have to be divisible by 23. Either one together with Step 1 closes it.
  Step 2 above is a self-contained proof of the 23 part.

## Checks

`python3 prove_zero_free.py` (stdlib, about 1 s):

- checks the recurrence against the closed form for n < 40;
- runs the recurrence mod M, checks that the state repeats after M steps, and checks the zero set is {753204};
- does the same mod 1104 over the period 255,024 and checks every zero has 23 | n and n = 36 mod 48;
- checks A^24 = B^24 = 1 and A^18 = B^18 = i mod 23;
- as an illustration of Step 2, checks v_23(u(n)) = v_23(n) for 2000 random n in the class and for v_23(n) = 1..8.

`--exact` also evaluates u(753204) as an exact integer (682,748 digits) and checks that v_23 = 1.
The same exact check was also run for n = 753204 + M with gmpy2, giving v_23 = 1.

Written with AI assistance (Claude). Each step is short enough to check by hand apart from
the period computation in Step 1, which the script does.
