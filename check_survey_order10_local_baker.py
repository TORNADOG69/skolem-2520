#!/usr/bin/env python3
"""Order-10 Positivity (survey eq. 16): checks for the Dec 23 follow-up.

f(x, y) = x + y + 2xy + 2 on the torus |x| = |y| = 1 (PR #25 section 0).
 1. f(x, y) = (1 + 2x)(y - M(x)) with M(x) = -(x + 2)/(2x + 1), an involution (M o M = id)
    of the unit circle with fixed points w, w^2 (w = e^{2 pi i/3}); |1 + 2x| >= 1 on |x| = 1.
 2. The four torsion points of PR #25 are (w, w), (w^2, w^2) (fixed points) and
    (-1, 1), (1, -1) (the 2-cycle {-1, 1} of M).
 3. At every point (x0, y0) of the curve C on the torus, the linearisation
    f(x0 e^{iu}, y0 e^{iv}) = i(a u + b v) + O(u^2 + v^2) has b/a real, so the small set is
    governed by ONE real linear form u + t v.  Checked at 2,000 random curve points, and
    the remainder bound |f - i(a u + b v)| <= 2.5 (u^2 + v^2) on 200,000 random samples.
 4. The covering arithmetic of Obstruction O (prints the table).
Pure Python 3 (cmath, random), about 5 s.
"""
import cmath, math, random
w = cmath.exp(2j*math.pi/3)
f = lambda x, y: x + y + 2*x*y + 2
M = lambda x: -(x + 2)/(2*x + 1)
random.seed(1)
bad = 0
for _ in range(20000):
    th = random.uniform(-math.pi, math.pi); x = cmath.exp(1j*th); y = cmath.exp(1j*random.uniform(-math.pi, math.pi))
    bad += abs(f(x, y) - (1 + 2*x)*(y - M(x))) > 1e-12
    bad += abs(abs(M(x)) - 1) > 1e-12          # M preserves the circle
    bad += abs(M(M(x)) - x) > 1e-9             # involution
    bad += abs(1 + 2*x) < 1 - 1e-12
print('1. factorisation, involution, |1+2x|>=1 on 20,000 samples: bad =', bad)
fix_ok = abs(M(w) - w) < 1e-12 and abs(M(w**2) - w**2) < 1e-12 and abs(M(-1) - 1) < 1e-12 and abs(M(1) + 1) < 1e-12
print('2. M fixes w, w^2 and swaps -1, 1:', fix_ok)
worst_im = 0; worst_rem = 0
for _ in range(2000):
    x0 = cmath.exp(1j*random.uniform(-math.pi, math.pi))
    if abs(2*x0 + 1) < 1e-3: continue
    y0 = M(x0); a = x0*(1 + 2*y0); b = y0*(1 + 2*x0)
    if abs(a) > 1e-9: worst_im = max(worst_im, abs((b/a).imag))
    for _ in range(100):
        u, v = random.uniform(-.3, .3), random.uniform(-.3, .3)
        rem = abs(f(x0*cmath.exp(1j*u), y0*cmath.exp(1j*v)) - 1j*(a*u + b*v))
        worst_rem = max(worst_rem, rem/(u*u + v*v))
print('3. max |Im(b/a)| on the curve = %.2e (0 up to rounding);  max remainder/(u^2+v^2) = %.3f (<= 2.5)' % (worst_im, worst_rem))
ok3 = worst_im < 1e-9 and worst_rem <= 2.5
print('4. covering arithmetic (Obstruction O): exclusion radius r(h,n) ~ exp(-K h^2 log n / 2) vs spacing exp(-2h)')
for K in (1e2, 1e6, 1e10):
    for n in (10**19, 10**100):
        # largest h with K h^2 log n / 2 <= 2h  ->  h <= 4/(K log n)
        print(f'   K={K:.0e} n=1e{round(math.log10(n))}: covering needs base-point height h <= {4/(K*math.log(n)):.2e} (no curve point has height that small except torsion)')
print('ALL PASS' if bad == 0 and fix_ok and ok3 else 'FAIL')
