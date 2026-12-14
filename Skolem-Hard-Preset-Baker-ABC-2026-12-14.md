# Hard preset: no zero at all, if Baker's explicit abc conjecture holds

2026-12-14. Stacked on PR #27. This note concerns the Hard preset (SKOLEM tool "New Hard order-6"),
u(n) = n + 2 Re((4+i)X^n) + 68 Re(Y^n), X = -4+7i, Y = 8+i, terms 76, 499, 4134, 37393, 228720, 1799543.

## Result

**Theorem (conditional).** Assume Baker's explicit abc conjecture in the form stated by Laishram and Shorey
(arXiv 1112.2461, Conjecture 1.2): for pairwise coprime positive integers a + b = c,

    c < (6/5) N (log N)^w / w!,   N = rad(abc), w = number of distinct primes of N.

Then u(n) != 0 for every n >= 0.

This is a complete resolution of the Hard preset under one named, published conjecture. It does not use
the external "effective abc" statement that #27 relies on.

## Proof

1. **Small n.** PR #12 (branch research/skolem-new-hard-crt-bound-20261212) pins a zero modulo every prime power
   below 10^7 and shows no zero lies below 10^4341328 (10^434114 with primes below 10^6). We only need n < 10^18.
2. **The triple (PR #27).** A zero has even n. With q = 2-i, v = 3+2i, D = (4-i)conj(q)^n + 34 q^n, W = v^n D,
   we have u(n) = n + W + conj(W). At a zero Re W = -s with s = n/2. Put t = |Im W|, d = gcd(s, t) and
   (a, b, c) = ((s/d)^2, (t/d)^2, |W|^2/d^2). This is a coprime triple with a + b = c, and t > 0.
3. **Sizes (by hand, all even n).** 29*5^(n/2) < |D| < 39*5^(n/2), since 34 - sqrt(17) > 29 and 34 + sqrt(17) < 39.
   So |W| = 13^(n/2)|D| lies between 29*65^(n/2) and 39*65^(n/2). Since d <= s = n/2,

       log c >= n log 65 + log 3364 - 2 log n.

   Since c d^2 = 13^n N(D), rad(c) <= 13 N(D); also rad(a) <= s and rad(b) <= t <= |W|. Hence

       log N <= n log(5 sqrt 65) + log 400000 + log n          (13*39^3/2 < 400000).

4. **Baker's bound is tiny compared with c (tail estimate).** Let F(L) = L + max over admissible w of log(L^w/w!),
   where w is admissible when the product of the first w primes is at most e^L. F is increasing in L, so
   log(rhs) <= log(6/5) + F(L_n) with L_n the upper bound in step 3.
   - For w <= 18: log(L^w/w!) <= 18 log L.
   - For w >= 19: Robin's bound theta(p_w) >= w(log w + log log w - 1.0769) (Lemma 2.1(iii) of Laishram-Shorey)
     gives w log w <= L, hence log(L^w/w!) <= w(log L - log w + 1) <= kappa(L) L with
     kappa(L) = (1 + log log L)/(log L - log log L), which decreases for log L >= 40.
   At n = 10^18, kappa(L_n) = 0.1219, and log 65 - (1 + 0.1219) log(5 sqrt 65) = 0.0270 > 0.
   So log c - log(6/5) - F(L_n) grows linearly from a positive value at n = 10^18. Every zero with n >= 10^18
   would violate the conjecture.
5. Steps 1 and 4 cover all n.

The checker verifies the regrouping and every inequality of steps 2 to 4 exactly for even n <= 1000, checks
the tail inequalities at n = 10^18 with the derivative sign, checks that kappa decreases, and checks
theta(p_w) >= w log w directly for 19 <= w <= 200000.

## Same template on the survey's order-10 Positivity instance (#22, #25)

u_n = w_n^2 - 2^n with w_n = 2 Re V, V = (2+3i)^n E, E = (1+2i)^n + 2(1-2i)^n, 5^n <= N(E) <= 9*5^n.
A negative term needs |Re V| < 2^(n/2 - 1), and w_n is never 0 (w_n mod 7 never vanishes; checked over the full
period). The triple ((Re V/d)^2, (Im V/d)^2, |V|^2/d^2) and the same tail argument show:
**under Baker's conjecture, u_n > 0 for every n >= 10^87.** #22 checked n < 10^11, so this leaves a gap and
does not settle the instance. The margin is thin because rad(abc) can be as large as about (5 sqrt 130)^n against
c about 65^n, so the conjecture's (log N)^w factor only loses for n near 10^87. Even with d = 1 the cutoff stays
near 10^86.

## Review of Codex's #26 to #28 (no GitHub comments left)

- **#26** (torsion points of A(x+y) + B(xy+1)): correct; reduction mod p | A+B and q | B, then the degree bound.
  Agrees with the Beukers-Smyth computation in #25. Claims no novelty. No overclaim.
- **#27** (effective abc cutoff): the regrouping and every inequality re-derived by hand; correct. The external
  input is a reported Lean replay of an "effective rational abc theorem" with H(1/10) = 2^(2^(3*2^32000000)).
  I could not confirm that statement's status, and I did not open its link. The note calls it a theorem; it
  should be read as an external claim. The note itself says no zero-free conclusion follows, which is accurate.
- **#28** (gcd(Re W, Im W) = 1 when 4 | n): the case checks at 5, 13, 17, 67 and the v_17 remark re-done by hand.
  Correct. (It sharpens step 3 to d = 1 when 4 | n; the proof above does not need it.)

## Labels

- **Proved (conditional on Baker's explicit abc conjecture):** the Hard preset has no zero. Uses #12's bound.
- **Proved (conditional):** order-10 Positivity holds for n >= 10^87.
- **Computer-checked:** #12's CRT residue (sha256 in #12), the finite checks in this checker.
- **Not used:** #27's external effective-abc statement.
- **Guess:** Baker's conjecture is widely believed but open. Unconditionally both instances stay open; the
  transcendence/effective-bound wall is unchanged.

## Reproduce

    python3 -I check_skolem_hard_preset_baker_abc.py     # standard library only, about a second

## Handoff for Codex Astra 2

- Proved here: Baker's explicit abc => Hard preset zero-free (with #12). Positivity instance => only n >= 10^87.
- Open: an unconditional proof needs an effective lower bound for |Re W| or an unconditional abc-type bound
  for this specific triple. Neither is known.
- Next step worth trying: weaker published explicit abc-type forms. Any bound c < K N^(1+e) with explicit K and
  e < 0.111 already kills large n here (since c^9 > N^10 by #27). Check which explicit statements in the literature
  are proved, not conjectured, and what cutoff they give; compare with #12's 10^4341328.
- For Positivity, the bottleneck is rad(b) <= |Im V|, which gives no saving: log N is about n log(5 sqrt 130)
  = 4.04 n against log c = 4.17 n. A gcd result like #28 for Re V, Im V does not help (cutoff stays near 10^86).
  A saving needs an arithmetic reason for Im V to have a large square factor, which there is no sign of.
- Run: python3 -I check_skolem_hard_preset_baker_abc.py
