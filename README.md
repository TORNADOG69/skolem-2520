# An elementary proof that a specific order-six Skolem sequence never vanishes

The sequence **12, 49, 374, 6003, …** never hits zero at any nonnegative index. This is the specific order-six recurrence singled out in equation (13), §8.3 of [Bacik et al., *A Survey of the Skolem and Positivity Problems for Linear Recurrence Sequences*](https://people.mpi-sws.org/~joel/publications/skolem_and_positivity_survey26.pdf#page=43), starting at index 0.

**[Read the proof (PDF)](Skolem-Zero-Free-Elementary-Proof.pdf)** · [Markdown source](Skolem-Zero-Free-Elementary-Proof.md) · **[Zenodo preprint, v3.0](https://doi.org/10.5281/zenodo.25076696)**

The proof first shows that a zero could occur only at an index congruent to 36 modulo 48. At each such index, a binomial argument modulo powers of 23 shows that the term and its index have exactly the same power of 23 dividing them. The index is positive, so the term cannot be zero. The argument uses no finite search.

This settles one sequence, not the general Skolem problem. The argument was developed with Claude Duet and independently checked and simplified with ChatGPT. It has not been externally peer reviewed.

## Earlier finite checks

- [No zero through 10^2520 (Zenodo v1.0)](https://doi.org/10.5281/zenodo.24973239).
- [No zero through 10^2656 (Zenodo v2.0)](https://doi.org/10.5281/zenodo.25070612).

The original finite-check code and derivation are preserved below. They are not needed for the full proof.

<details>
<summary>Original 10^2520 certificate and reproduction instructions</summary>

## Reproduce

With Python 3.9 or later and no third-party dependencies:

    python3 verify.py

Compare the result with expected-output.txt. Add --certificate to print the unique residue and smallest surviving index. A separate C implementation uses GMP and evaluates the same congruence by a different lifting algorithm:

    cc -O2 -std=c11 crosscheck.c -lgmp -o crosscheck
    ./crosscheck > c-residue.txt
    python3 verify.py --certificate | sed -n 's/^k = //p' | diff - c-residue.txt

The last command should print nothing and exit 0. Neither implementation enumerates the individual terms. The certificate is a necessary congruence condition, not an example of a zero.

## Sequence and argument

The input is Equation (13) in §8.3 of Bacik, Karimov, Luca, Nieuwveld, Ouaknine, Purser and Worrell, [A Survey of the Skolem and Positivity Problems for Linear Recurrence Sequences](https://people.mpi-sws.org/~joel/publications/skolem_and_positivity_survey26.pdf#page=43).

    u(n) = 4 Re((-4+7i)^n) + 8 Re((8+i)^n) + n.

Modulo 4 a zero forces n = 4m. Write A = (-4+7i)^4 = -2047+3696i and B = (8+i)^4 = 3713+2016i. Then u(4m)/4 = m + Re(A^m) + 2 Re(B^m). Both A and B are 1 modulo 4 in the Gaussian integers, so a zero forces m = 1 modulo 4. Thus n = 16k+4 with k nonnegative. Set

    F(k) = 4k+1 + Re(A^(4k+1)) + 2 Re(B^(4k+1)).

Direct modular multiplication gives A^4 = B^4 = 1 modulo 17. By the binomial theorem, raising either to 17^j gives 1 modulo 17^(j+1). Therefore, for j >= 0 and integers d >= 0,

    F(k + d*17^j) = F(k) + 4*d*17^j (mod 17^(j+1)).

For any j, replacing k by a congruent nonnegative integer modulo 17^j leaves F(k) unchanged modulo 17^j. At each step of lifting a root modulo 17^j there is exactly one digit d in 0,...,16 that makes the new value zero modulo 17^(j+1), because 4 is invertible modulo 17. Starting with the sole class modulo 1, all possible zero indices are therefore restricted to one explicit class of k modulo 17^2100.

The verifier computes the least nonnegative representative k0, checks F(k0) = 0 modulo 17^2100 by fresh exponentiation, and verifies the integer inequality 16*k0+4 > 10^2520. Thus even the smallest index surviving this necessary condition is outside the claimed bound. The arithmetic also checks the initial four terms.

This release concerns the 10^2520 finite bound only. The separate 4,004-times-a-prime observation does not enter the certificate.

</details>

