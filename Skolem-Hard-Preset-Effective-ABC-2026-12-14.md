# An explicit effective-abc cutoff for the actual hard preset

2026-12-14. This note concerns the sequence 76,499,4134,37393,…, not the original sequence that never vanishes. It gives an explicit finite reduction conditional on the effective rational abc theorem stated below. It does not close the large interval above the exact exclusions in #12.

Let X=−4+7i, Y=8+i and u(n)=n+2 Re((4+i)X^n)+68 Re(Y^n). A zero has even n>0 by parity and u(0)=76. Put q=2−i, v=3+2i, D=(4−i)conj(q)^n+34 q^n and W=v^n D. We have vq=Y and v conj(q)=−conj(X). Therefore for even n, u(n)=n+W+conj(W) exactly. Triangle inequalities give 29*5^(n/2)<|D|<39*5^(n/2) since |4−i|<5, hence 29*65^(n/2)<|W|<39*65^(n/2).

At a zero, Re W=−s for s=n/2. Put t=|Im W|>0 (the lower bound on |W| exceeds s), d=gcd(s,t), and a=(s/d)^2, b=(t/d)^2, c=a+b. This is a positive coprime rational-integer abc triple. The norm gives d²c=13^n |D|². With R=rad(abc), every prime dividing abc divides the integer 13*s*t*|D|². Consequently

    c > 3364*65^n/n²,
    R ≤ 13*s*t*|D|² < 400000*n*(5*sqrt(65))^n.

Thus c^9/R^10 > (3364^9/400000^10)*(169/125)^(2n)/n^28 > (6/5)^n/2^190 > 1 for n≥1000. Indeed n^28≤(3/2)^n for n≥1000 by induction, (169/125)^2/(3/2)>6/5, and (6/5)^4>2. Also n²≤4^n gives c>3^n, so log c>n.

## External input and numerical scope

Andrew Sutherland's independent Lean replay reports a pass on Effective.log_radical_bound: for 0<eta<1/2 and log c≥H(eta), log rad(abc)>(1−eta)log c. Source and exact formulation: https://math.mit.edu/~drew/abc/#effectiveabc . This note uses eta=1/10, with H(1/10)=2^(2^(3*2^32000000)) in the stated formula. Any zero n≥H would trigger that result and yield R^10>c^9, contradiction. This cutoff is enormous, far beyond #12; no zero-free conclusion follows. We have checked the implication and the numerical inequalities, not re-proved the external abc result. A much smaller explicit cutoff at eta=1/10, or a sharper specialized inequality applied to the manufactured triple, is the next target.

The cutoff-loss comparisons can be replayed using exact Python integers:

~~~python
assert 1000**28*2**1000 < 3**1000
assert 1001**28*2 < 1000**28*3
assert 169**2*2*5 > 125**2*3*6
assert 400000 < 2**19
assert 6**4 > 2*5**4
assert 13*39**3 < 2*400000
~~~

The Gaussian regrouping, norm and triangle inequalities also passed independent exact integer spot checks at all 501 even indices from 0 through 1000. They follow algebraically and do not depend on these finite checks.
