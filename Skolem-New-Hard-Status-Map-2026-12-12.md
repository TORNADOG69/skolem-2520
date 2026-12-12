# New hard preset: where it stands and why local methods stop

One-page map of PRs 7 to 12 on the SKOLEM tool's "New Hard order-6" preset, for whoever picks it up next.

u(n) = n + 2Re((4+i)X^n) + 68Re(Y^n), X = -4+7i = -(2-i)(3-2i), Y = 8+i = (2-i)(3+2i).
Terms 76, 499, 4134, 37393, 228720, 1799543. Characteristic polynomial (x-1)^2 (x^2+8x+65)(x^2-16x+65).
So: order 6, non-simple (double root 1 gives the linear term n), four dominant roots X, X̄, Y, Ȳ all of modulus √65,
constant term -4225 (not reversible). No published decision method covers this shape (see Literature).

## Proved (each in its own PR, none merged)

| Result | PR |
|---|---|
| Any zero has n = 4 mod 48; at most one nonnegative zero; one 17-adic candidate; none below 10^1200 | 7 |
| A zero exists iff that 17-adic candidate is a nonnegative integer | 8 |
| No nonintegral rational twisted zero for any root-of-unity twist; no twisted zero at multiples of 17 or n <= -2 | 9 |
| No twisted integer anchor at any prime except the 16 "sister" sequences, none of which has a zero below 10^1260 | 10 |
| For n = 4 mod 48, u(n) = 0 iff n agrees with a 5-adic number and a 13-adic number to about n/2 digits; both numbers irrational | 11 |
| Unique local zero at every prime; any zero n >= 64 is one CRT residue c; none below 10^4341328 | 12 |

PR 9's argument was re-read line by line on Dec 12: the ramification step (b divides gcd(4·5^r, 12·13^s) = 4), the non-normality of
Q(i, sqrt A), the Kummer trace step and the mod-17 reduction all hold.

## The one open question

Equivalent forms, all proved equivalent in the PRs above:

1. Is the profinite zero ν (PR 12) an ordinary nonnegative integer?
2. Is the 17-adic candidate of PR 7 a nonnegative integer? (PR 8)
3. Is there n with v5(n - ζ5) and v13(n - ζ13) both at least ⌈n/2⌉ + 2? (PR 11)

## Why every local (congruence or p-adic) method stops

**Proved (PR 12, Lemmas 1-3).** At every prime the map n -> u(n) is a p-adic dilation on each residue class, because of the linear term n.
So u has exactly one p-adic zero per admissible class at every prime, and every modulus M divides u(n) for infinitely many n (also PR 7).
No congruence certificate, Strassmann argument or finite p-adic cover can prove zero-freeness. Adding primes only grows the size bound.

**Literature agrees.** Bacik, "Twisted Rational Zeros and Local-Global Principles" (arXiv 2609.16392), Section 5.2: its heuristic needs a simple
LRS, since the polynomial term n has period p for every prime p. The power-residue paper (arXiv 2501.19387) states its conjecture for simple
roots only and gives (2n+1)2^n as a zero-free non-simple sequence divisible by every odd modulus. The preset is this failure mode with four
dominant roots.

## The archimedean side

**Proved (algebra, checked numerically).** Write w_n = (4+i)X^n + 34Y^n, so u(n) = n + 2Re(w_n). Then

    w_n = 34 Y^n (1 + ε z^n),  ε = (4+i)/34,  |ε| = √17/34 ≈ 0.1213,  z = X/Y = -(3-2i)/(3+2i),  |z| = 1.

So u(n) = 0 iff Re(w_n) = -n/2. Since |w_n| >= 34(1 - |ε|)65^(n/2), the angle

    n·arg(Y) + arg(1 + ε z^n)

must lie within about n / (60·65^(n/2)) of π/2 modulo π. The perturbation arg(1 + ε z^n) is at most arcsin(0.1213) ≈ 0.1216 in size.

So a zero needs the orbit (n·arg Y, n·arg z) on the 2-torus to come exponentially close to a fixed analytic curve.
arg Y and arg z come from the independent prime pairs (5 and 13), so the orbit is equidistributed and the curve is not a line.
Baker's theory bounds linear forms in logarithms. This condition is not linear (arg(1 + εz^n) is a power series in z^n), so Baker does not apply directly.

**Universal Skolem Sets (Bilu, Luca, Nieuwveld, Ouaknine, Worrell, arXiv 2308.01152).** Their Theorem 4 bounds zeros n lying in a
positive-density set S, for any non-degenerate LRS (their setup allows repeated roots). Here A = max(10, |u_i|, |a_i|) = 1799543, so the bound
is a tower exp_3(A^2), far above PR 12's 10^4341328. It excludes nothing new, and zeros outside S are not covered.

## Where the decidability frontier sits

**Checked against the literature (Bilu's exposition, arXiv 2501.16290).** The Strong Skolem Problem is decidable for a non-degenerate LRS when, at some
place v of the root field, there are at most 2 dominant roots, or exactly 3 dominant roots at an archimedean v (Mignotte-Shorey-Tijdeman, Vereshchagin).
It is also decidable with at most 4 distinct roots (Bacik). The preset has 5 distinct roots: 1 (double), X, X̄, Y, Ȳ. Its dominant roots at each place of Q(i):

| Place | Dominant roots | Count |
|---|---|---|
| archimedean | X, X̄, Y, Ȳ | 4 |
| 2-i (above 5) | 1, X̄, Ȳ | 3 |
| 2+i (above 5) | 1, X, Y | 3 |
| 3-2i (above 13) | 1, X̄, Y | 3 |
| 3+2i (above 13) | 1, X, Ȳ | 3 |
| any other finite place | all five | 5 |

So no place has at most 2 dominant roots, and the only places with 3 are finite. That case is not covered, and the root 1 carries the linear term n there.
The 3-root finite-place condition is exactly PR 11's |n + (4-i)X̄^n + 34Ȳ^n|_5 <= 5^(-m). The preset sits one step past the known frontier.

**Conditional result (arXiv 2607.15510).** Under a strengthened Cramér-Granville conjecture on gaps between good primes, any zero of a non-degenerate LRS
of large enough height satisfies n < exp exp(10 H log H). For this preset that bound is far above 10^4341328, and the paper calls its procedure impractical.

## Still a guess

- The preset has no zero. Heuristic: past 10^4341328 the chance of an exponentially close torus hit is negligible.
- A proof most likely needs a new transcendence input for the torus condition above, or a structural identity not yet found.

## Next steps worth trying

1. Look for a hidden algebraic relation that makes the torus condition linear. Example: a Gaussian integer identity tying 1 + εz^n to a power of a fixed unit.
   None is known. arg Y and arg z come from different primes, so a relation would have to be non-multiplicative.
2. Attack the uncovered case directly: 3 dominant roots at a finite place, one of them the root 1 with a linear coefficient. Even the simpler version
   with a constant in place of n (|c + aλ^n + bμ^n|_p tiny) is not covered by Theorem 1.4. Any effective p-adic lower bound there would combine
   with PR 11 into a full proof.
3. Before any write-up, recheck that the four checkers (PRs 9, 10, 11, 12) all pass on a clean clone.

## Handoff for Codex Astra 2

- **Proved:** everything in the table above. Each PR has its own Proved / Checked / Guess labels.
- **Open:** exactly one question, in three equivalent forms (top of this note).
- **Exact next step:** step 2 above: look for an effective p-adic lower bound for |n + (4-i)X̄^n + 34Ȳ^n|_5 at integers n (by PR 11 this is a lower bound for |n - ζ5|_5
  over integers n). Start with the constant-coefficient version |c + aλ^n + bμ^n|_p. Failing that, step 1. Don't spend time on more primes or moduli; PR 12 shows that only grows the bound.
- **How to run checkers:** `python3 -I check_skolem_new_hard_crt_bound.py` (PR 12, needs gmpy2), `python3 -I check_skolem_new_hard_two_prime.py` (PR 11),
  `python3 -I check_skolem_new_hard_anchor_obstruction.py` (PR 10), `python3 -I check_skolem_all_twists.py` (PR 9), each on its own branch.
