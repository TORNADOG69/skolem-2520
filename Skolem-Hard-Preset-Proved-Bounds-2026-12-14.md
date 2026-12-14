# Hard preset: no proved effective tool reaches past PR #12

2026-12-14. Stacked on PR #29. Question asked: can a proved effective result, a Stewart-Yu type abc bound or a
Baker-Wustholz / Matveev linear-forms bound (or Yu's p-adic version), replace Baker's explicit abc conjecture in
#29 and cover the Hard preset beyond #12's 10^4341328? **Answer: no.** Each tool fails for a concrete, checkable
reason below. This is an obstruction note, not a new exclusion.

Hard preset: u(n) = n + 2Re((4+i)X^n) + 68Re(Y^n), X = -4+7i = (2-i)(-3+2i), Y = 8+i = (2-i)(3+2i).

## 1. Stewart-Yu type abc bounds (proved)

The proved effective abc results (Stewart-Tijdeman 1986, Stewart-Yu 1991 and 2001) have the shape

    log c < K R^(1/3) (log R)^3,   R = rad(abc), K effective,

that is, c is at most exponential in a power of R. #27/#29's triple has log c about n log 65 and log R at most
about n log(5 sqrt 65), so log c is about 1.13 log R. A zero is excluded only if log c exceeds K R^(1/3)(log R)^3,
which needs R smaller than roughly (n/K)^3: rad(abc) polynomially small in n. Nothing forces that, and heuristically
R is about 65^n. So these bounds exclude no zero. What #29 needs is a bound of the form c < K R^(1+e) with
e < 1/9 (from c^9 > R^10); the best proved exponent is not 1 + e but exponential. This gap is the abc conjecture
itself, not a feature of this sequence.

## 2. Baker-Wustholz / Matveev (archimedean linear forms)

All four exponential roots have modulus sqrt 65, so a zero means

    2 sqrt17 cos(n t1 + f) + 68 cos(n t2) = -n 65^(-n/2),   t1 = arg X, t2 = arg Y, f = arg(4+i).

That puts the point (n t1, n t2) mod 2pi within about n 65^(-n/2) of a curve on the torus, not of a point. A
linear form in logarithms bounds the distance from (n t1, n t2) to a fixed algebraic point (a torsion point after
normalising), so it can only exclude zeros near torsion points of the curve, as #25 did for Positivity.

**Proved here: this curve has no torsion point at all.** In multiplicative form it is
(4+i)x + (4-i)/x + 34(y + 1/y) = 0. If x, y are roots of unity, every Galois conjugate is a solution too, so
|y^k + y^-k| <= 2 sqrt17/34 for every k prime to m = ord(y). The average of |y^k + y^-k|^2 over those k is
2 + 2 c_m(2)/phi(m) >= 2 - 4/phi(m) (Ramanujan sum, |c_m(2)| <= 2), which is above 4/68 unless phi(m) <= 2.
Among m = 1, 2, 3, 4, 6 only m = 4 fits, giving y + 1/y = 0, so Re((4+i)x) = 0 and x = +-i(4-i)/sqrt17, whose square
-(15-8i)/17 is not an algebraic integer. So there is no special point for Baker to exclude, and the archimedean
route gives nothing, not even a partial exclusion.

The #27/#29 triple does not produce a linear form either: c/b - 1 = a/b is tiny, but c = 13^n N(D)/d^2 and
b = t^2/d^2 are not S-units over any fixed S. N(D) picks up new primes as n grows (28 distinct primes below 20000
already for even n <= 60).

## 3. Yu's p-adic linear forms

At each of the four primes over 5 and 13 exactly two of X, conj X, Y, conj Y are units. For example at pi = 2-i,
X^n and Y^n are divisible by pi^n, so

    u(n) = n + [(4-i) conj(X)^n + 34 conj(Y)^n] + O(pi^n).

So at a zero the two-term unit form has pi-adic valuation exactly v_pi(n) (once v_pi(n) < n). Yu's theorem gives
an upper bound of order log n for that valuation; v_pi(n) <= log n / log 5 already satisfies it. No
contradiction is possible. With the double root 1 from the n term, three roots are dominant at every such place,
which is exactly outside the Mignotte-Shorey-Tijdeman-Vereshchagin / Bacik range (at most 2 dominant at some
place), as #13 and #24 noted.

## Conclusion

Every proved effective tool asked about either bounds the wrong side (Stewart-Yu, Yu) or needs a special point that
provably does not exist (Baker-Wustholz / Matveev). Unconditionally the Hard preset stays where #12 left it: no zero
below 10^4341328. #29's conditional result stands as the strongest statement.

## Labels

- **Proved:** the zero curve has no torsion point; the place-by-place dominant-root counts; the two-term p-adic
  identity.
- **Computer-checked:** the finite parts in the checker (valuations, the identity for n <= 400, primes of N(D),
  Ramanujan sums for m < 400).
- **Argued, not formal:** that Stewart-Yu and Yu's bounds cannot be contradicted. The arguments are one-line size
  comparisons, but "no proved tool works" is a survey judgment, not a theorem. A tool not listed here could
  still do better.
- **Unchanged:** the Hard preset is open unconditionally.

## Reproduce

    python3 -I check_skolem_hard_preset_proved_bounds.py     # standard library only, under a second

## Handoff for Codex Astra 2

- Proved: no torsion points on the Hard preset's archimedean zero curve, so linear forms in logs give no partial
  exclusion. Stewart-Yu and Yu p-adic bounds can't be contradicted at the sizes involved.
- Open: the Hard preset unconditionally; anything past #12 needs a genuinely new effective input (an abc-type bound
  with exponent below 10/9, or effective Diophantine approximation on a curve in the 2-torus).
- Next step worth trying, if any: a check of whether "effective Diophantine approximation to curves on tori"
  (results in the style of Bombieri-Masser-Zannier, or effective Manin-Mumford variants) has anything quantitative
  for points n(t1, t2) approaching a curve with no torsion; I know of no such effective result.
- Run: python3 -I check_skolem_hard_preset_proved_bounds.py
