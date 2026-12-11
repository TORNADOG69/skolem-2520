# A mixed-prime Skolem certificate for a signed four-root recurrence

This is an explicit example of combining the [backward-anchor certificate](Skolem-Local-Certificates-2026-12-11.md) across branches. It is a worked example, not a general decision procedure or a priority claim.

Let

    u(n) = 37·11^(n+2) − 64·19^(n+2) + 28·31^(n+2) − 59^(n+2).

Then u(n) is nonzero for all n ≥ 0. The first four terms are 4800, 239040, 5942400, and −65819520, so a uniform sign is not the certificate. The backward extension has u(−2)=u(−1)=0: these two values are respectively the sum of the coefficients and the sum of each coefficient times its base. The only two zeros at integer indices are −2 and −1.

## Split by parity, then use one prime on each half

The diagonal matrix A with entries 11, 19, 31 and 59 is invertible modulo both 3 and 5. Its square is the identity modulo both primes. Treat u(n) as the sequence with state A^(n+2) times the all-ones vector and row coefficients (37, −64, 28, −1).

- Even n: use the backward zero at −2 and p=3. The first difference across two indices is u(0)−u(−2)=4800, with 3-adic valuation 1. The backward-anchor lemma gives v₃(u(n))=1+v₃((n+2)/2).
- Odd n: use the backward zero at −1 and p=5. The first difference is u(1)−u(−1)=239040, with 5-adic valuation 1. The same lemma gives v₅(u(n))=1+v₅((n+1)/2).

The valuations are finite for every nonnegative n. Swapping the primes fails the stated first-order condition at these anchors: v₅(4800)=2 and v₃(239040)=2. This verifies a concrete certificate with different primes, not an impossibility statement about other single-prime proofs.

To extend the formulas to n below the corresponding anchor, write G=A² and B=G−I. Each term of the generalized binomial expansion of (I+B)^m for negative integer m still has an integer binomial coefficient and converges p-adically as B is divisible by p. The identity j·binom(m,j)=m·binom(m−1,j−1) still holds. The proof's lower bound for terms with j≥2 survives, so the same valuation formulas hold at every integer except the two anchors. This proves the assertion about the complete integer zero set.

## What this shows, and what it does not

For any list of finitely many whole-class exclusion certificates, coverage of all surviving progressions is a finite arithmetic question: reduce the classes to their least common period and check that none remains. The hard part is finding a complete list, or proving one has to exist. This example does neither for arbitrary recurrences.

In the original survey sequence, the backward-zero certificate with an ordinary negative-integer anchor cannot be applied. For m≥1 its real exponential part at −m has absolute value at most 12/(√65)^m. For m≥2 this is less than 1, while the linear term is −m, and u(−1)=−17/65 directly. The original proof instead used the phase of a particular residue class to obtain exact cancellation modulo powers of 23. Thus the two kinds of local argument are distinct.

## Reproduce

    python3 check_skolem_mixed_prime_20261211.py

The checker verifies the exact anchors and slopes, then tests 2,520 forward indices and 500 backward indices (including the two anchors). Those samples are diagnostic; the anchor certificate proves the unbounded claim.
