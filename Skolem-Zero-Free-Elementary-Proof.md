# The order-six recurrence in §8.3 never hits zero

Let $X=-4+7i$, $Y=8+i$, and $u_n=4\operatorname{Re}(X^n)+8\operatorname{Re}(Y^n)+n$, for $n\geq0$. This is the sequence $12,49,374,6003,\ldots$ in equation (13), §8.3 of [Bacik et al., *A Survey of the Skolem and Positivity Problems for Linear Recurrence Sequences*](https://people.mpi-sws.org/~joel/publications/skolem_and_positivity_survey26.pdf#page=43).

**Theorem.** For every integer $n\geq0$, $u_n\ne0$.

**1. Identify the only possible indices.** Since $u_n\equiv n\pmod4$, a zero must have $n=4k$. In the Gaussian integers,
$$
X^4=-2047+3696i\equiv5\pmod{12},\qquad
Y^4=3713+2016i\equiv5\pmod{12}.
$$
Consequently $u_{4k}\equiv4k+12\cdot5^k\equiv4k+12\pmod{48}$, since $5\equiv1\pmod4$. Any zero must therefore have $n\equiv36\pmod{48}$. In particular $n=12m$ with $m$ positive and odd.

**2. Rule out every such index.** Cubing the two displayed fourth powers modulo $23$ gives $X^{12}\equiv Y^{12}\equiv-2i\pmod{23}$. For either $w=X^{12}$ or $w=Y^{12}$, this gives $w\equiv-\overline{w}\pmod{23}$. If $C\equiv D\pmod{23^j}$ with $j\geq1$, the binomial theorem gives $C^{23}\equiv D^{23}\pmod{23^{j+1}}$: the linear term gains a factor of $23$, and all terms of order at least two are divisible by $23^{2j}$.

Write $m=23^s t$, where $23\nmid t$ and $t$ is odd. Iterating the lifting rule $s$ times and then raising to $t$ gives
$$
w^m\equiv(-\overline{w})^m=-\overline{w}^m\pmod{23^{s+1}}.
$$
Thus $2\operatorname{Re}(w^m)\equiv0\pmod{23^{s+1}}$; since $2$ is invertible modulo this power, the real part vanishes modulo $23^{s+1}$. Applying this to both terms gives $u_n\equiv n\pmod{23^{s+1}}$. But $n=12m$ has exactly $s$ factors of $23$, so $u_n\ne0$. This proves the theorem.

The argument handles this **one sequence** and makes no assertion about the general order-six Skolem problem. It is consistent with the survey's Proposition 53: an index whose term vanishes modulo $23^K$ need not be the same for every $K$. On the class $n\equiv36\pmod{48}$, the congruence above means that a term vanishes modulo $23^K$ exactly when $23^K\mid n$.

This note is an independently checked simplification of the AI-assisted [proof on the Claude Duet branch](https://github.com/TORNADOG69/skolem-2520/blob/zero-free-proof-2026-12-11/Skolem-Zero-Free-Proof-2026-12-11.md). The branch's reproducer passed with its optional exact check. The proof above replaces its modular scan with two fourth powers and needs no computer search. It has not been externally peer reviewed.
