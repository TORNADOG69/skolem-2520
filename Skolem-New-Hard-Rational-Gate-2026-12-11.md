# Rational points on the new hard sequence's 17-adic branch

[PR #7](https://github.com/TORNADOG69/skolem-2520/pull/7) reduces the [SKOLEM tool](https://skolem.mpi-sws.org/) example \(76,499,4134,\ldots\) to a unique 17-adic zero on the progression \(4\bmod48\). Here we rule out every nonintegral rational anchor and every integer anchor introduced only by interpolation. Thus the candidate is either irrational or a genuine positive integer zero. Irrationality remains unproved.

Write \(\alpha=(-4+7i,-4-7i,8+i,8-i)\), \(c=(4+i,4-i,34,34)\), and \(u(n)=n+\sum_j c_j\alpha_j^n\). Embed \(\mathbb Q(i)\) in \(\mathbb Q_{17}\) with \(i\equiv4\pmod{17}\). Write \(\alpha_j=\omega_j v_j\), where \(\omega_j\) is the sixteenth root of unity congruent to \(\alpha_j\) modulo 17, and \(v_j\in1+17\mathbb Z_{17}\). The 17-adic function in the **index** coordinate on this branch is
\[
  f(x)=x+\sum_j c_j\,\omega_j^4\exp(x\log v_j),\qquad x\in\mathbb Z_{17}.
\]
It agrees with \(u(n)\) at \(n\equiv4\bmod16\), hence on \(4\bmod48\). The unique lifted zero from PR #7 is a zero of \(f\); the residue \(4\bmod48\) imposes no extra condition on the index coordinate in \(\mathbb Z_{17}\).

## 1. Nonintegral rational points cannot be zeros

Take \(x=a/b\in\mathbb Z_{17}\) in lowest terms, \(b>1\). Each \(t_j=\omega_j^4\exp(x\log v_j)\) is algebraic, with
\[
 t_j^b=\omega_j^{4b-a}\alpha_j^a .
\]
Let \(K=\mathbb Q(\zeta_{\operatorname{lcm}(16,b)})\), embedded in an algebraic closure of \(\mathbb Q_{17}\), and \(L=K(t_1,\ldots,t_4)\). This is Galois over \(K\) because \(K\) contains all \(b\)-th roots of unity and \(L\) is the splitting field of these four binomials.

For each \(p=5,13\), each \(\alpha_j\) has valuation exactly 1 at a prime of \(\mathbb Q(i)\) above \(p\): its norm is \(65\). At a prime of \(K\) above that prime its normalized discrete valuation is \(e_p=\varphi(p^{v_p(b)})\), taking \(\varphi(1)=1\). Indeed, the \(p\)-power part of the cyclotomic field is totally ramified and its prime-to-\(p\) part is unramified there; \(\mathbb Q(i)\) is unramified at both primes. If both \(e_5,e_{13}\) were divisible by \(b\), then \(b\) would be a power of 2 (their odd prime factors are disjoint), in which case both indices are 1. Thus \(b\nmid e_p\) at one of these primes. The valuation of the right side of the displayed identity at that prime is \(a e_p\) because the root of unity is a unit. Since \(\gcd(a,b)=1\), this valuation is not divisible by \(b\). Therefore \(t_j\notin K\), for every \(j\).

Each trace \(\operatorname{Tr}_{L/K}(t_j)\) is zero: the automorphisms send \(t_j\) to \(t_j\) times a \(b\)-th root of unity, and some automorphism multiplies it by a root of unity different from 1. Thus if \(f(x)=0\), taking the trace of the equality gives \([L:K]x=0\). This is impossible for a nonintegral rational \(x\). No transcendence conjecture is needed.

## 2. Integer points are genuine, not twisted

Let \(\zeta\) be the sixteenth root of unity congruent to 3 modulo 17; 3 generates \(\mathbb F_{17}^{\times}\). Then \(i=\zeta^{12}\) and \(\omega_j=\zeta^{\ell_j}\) with \(\ell=(11,14,13,12)\), obtained by reducing the four roots modulo 17. At an integer \(r\),
\[
 f(r)=r+\sum_j c_j\alpha_j^r\zeta^{\ell_j(4-r)}.
\]
The basis \(1,\zeta,\zeta^2,\zeta^3\) of \(\mathbb Q(\zeta)/\mathbb Q(i)\) separates exponent classes modulo 4.

* If \(r\) is odd, the four exponents occupy four different classes, leaving a single nonzero term in each nonconstant class. No cancellation is possible.
* If \(r\equiv2\bmod4\), the two terms contributing to the \(\zeta^2\) class are those for \(-4+7i\) and \(8+i\). Their complex magnitudes are \(\sqrt{17}\,65^{r/2}\) and \(34\,65^{r/2}\), so they cannot cancel.
* If \(r=4k\) with even \(k\), all phase factors are in \(\mathbb Q(i)\). The first two are an odd power of \(i\) and \(-1\), respectively, since \(\zeta^4=-i\). The first two coefficients reduce to \(i\) modulo 2, and the \(\alpha_j^{4k}\) reduce to 1 modulo 2. The constant \(r\) and the latter two coefficients vanish modulo 2. The result is \(1+i\ne0\) in \(\mathbb Z[i]/2\); negative powers can be reduced in this ring as well since the norms are odd.
* If \(k\equiv3\bmod4\), the phase vector is \((-1,1,-1,1)\), so the exponential part is purely imaginary under the complex embedding. Its sum with the nonzero real number \(r\) cannot vanish.

The only possible case is \(r\equiv4\bmod16\), when all phases are 1 and \(f(r)=u(r)\). Negative such integers satisfy \(r\le-12\), and the magnitude of their exponential sum is at most \((2\sqrt{17}+68)65^{-6}<1\), so none vanishes. Conversely a nonnegative zero of \(u\) is in the \(4\bmod48\) gate from PR #7 and is therefore a zero of \(f\).

**Consequence.** The new hard sequence hits zero if and only if the unique 17-adic candidate is rational. This is an exact rationality reduction, not a proof of irrationality. It eliminates nonintegral rational and off-branch integer aliases, so either a verified rational reconstruction or a proof of irrationality would now settle the example.

Context: [Bacik et al., *Twisted Rational Zeros and Local-Global Principles for Linear Recurrence Sequences*](https://arxiv.org/abs/2609.16392) studies the general relationship between rational p-adic zeros and twists. Here valuation and field trace prove the exclusion directly for this branch. Run `python3 -I check_skolem_new_hard_rational_gate.py` for exact checks of the branch constants and congruence cases.

