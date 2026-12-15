# Independent arithmetic check of the near-zero candidates in PR #31

Dec 15, 2026. Companion to the [positivity scan in PR #31](https://github.com/TORNADOG69/skolem-2520/pull/31) for survey §8.4, Eq. (16). The result for the whole 9e18 interval is not independently replayed here. We certify the **listed** candidates and provide a drop-in replacement scan whose error bound does not depend on the implementation of libc cosine.

## What was checked

- Outward-rounded integer intervals certify every one of the 30,800 published near-zero records: the smallest certified |g(n)| is about 1.588959886336967e-19 at n=5029155584456635671. The checker proves every listed candidate above 2^(-100) (far above the sign threshold for n>=400). The first 400 terms were checked directly in exact integer arithmetic. The shipped 128-bit phase constants are certified against Machin/arctangent rational enclosures. These checks do not certify that the list is complete.
- A compiled guarded scanner ran the five base seeds 723575 through 723579 of the genuine 47-level schedule, evaluating 66,618,128 points. It retained 1,303 hits; all 1,303 independently passed integer interval checking. Under baseline libc, the same seeds showed 1,302 hits: the additional guarded candidate is a borderline top-threshold case, not a negative term. Neither the sample nor the existing list substitutes for a full rerun.
- The older decimal output `%.6e` can round a threshold-adjacent value across a downstream cutoff. The guarded scanner prints exact binary64 values using `%a`. Prefer to save EVERY top-level hit and interval-check every hit with |g_hat| < 2e-14. Every remaining retained hit has positive separation by the error bound below.

## Bound for the replacement cosine

Use strict IEEE round-to-nearest binary64 on each operation, including the integer conversion, without fused multiply-add, reassociation, excess precision, or fast-math; and the correctly rounded hexadecimal binary64 constants supplied in the source. These are explicit runtime/compiler assumptions, not established merely by the format assertion. The exact unsigned 128-bit modular product is unchanged.

Let u=2^-53. For n<2^63, phase rounding plus the top-word truncation costs at most 3*2^-65 turns, or less than u radians. After exact quarter-turn folding, nearest tau (2π), rounded conversion of the folded integer, exact power-of-two scaling and rounded multiplication alter the argument by less than 8u more. Cosine is 1-Lipschitz. For x this close to [0,π/2], x² and its rounded version are bounded by 5/2. Rounding x² changes the polynomial by less than 3u because the sum of absolute derivative terms on [0,5/2] is less than 1. The degree-20 Taylor remainder is at most (5/2)^11/22! < u.

For the Horner pass, the jth term has at most 2j+2 rounding factors including the rounded coefficient. The product accumulation is bounded by (2j+3)u. The exact rational sum of (2j+3)(5/2)^j/(2j)! for 0<=j<=10 is below 12, so this costs less than 12u. No subnormal product is possible: the smallest nonzero squared input is above 2^-124, with coefficient magnitudes above 2^-63; internal additions j>=1 cannot nearly cancel, and final near cancellation against 1 is exact by Sterbenz. Thus each cosine's error is below 25u. The final weighted sum has error below 79u < 1e-14, including its 4u arithmetic allowance. It fits the existing covering slack. A separate exact arithmetic pass checked all 47 covering inequalities with over 1.7e-13 margin after allowance for both evaluation errors.

## Reproduction

Download the parameter and hit files from #31 into this directory. The checker takes one or more hit-list files; only their first column (index) is used.

```sh
cc -std=gnu11 -O3 -ffp-contract=off -fno-fast-math -fexcess-precision=standard fast_scan_guarded.c -o guarded -lm
./guarded fast_scan_params_9e18.txt 723575 723580 shard.txt
python3 -I check_guarded_hits.py shard.txt fast_scan_hits_9e18_below_1e-14.txt
```

For an independent finite certificate, run all 1,173,572 base seeds using disjoint adjacent shards, verify their coverage, preserve all exact hexadecimal hits, and use the integer checker on every close hit. This PR does not claim that full rerun, positivity for all terms, or progress on the separate hard Skolem preset. Separately, Eq. (16) **never equals zero**: X and Y are congruent modulo 3 in the Gaussian integers, hence w(n)=2Re(X^n)+4Re(Y^n) is a multiple of 3 and u(n) is congruent to -2^n modulo 3. That does not rule out negative terms.
