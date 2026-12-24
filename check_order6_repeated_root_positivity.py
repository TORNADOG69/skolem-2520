#!/usr/bin/env python3
"""Order-6 repeated-root Positivity: an explicit instance from the Ouaknine-Worrell (SODA 2014)
hardness construction, settled.

  lambda = (3+4i)/5,  theta = arg(3+4i),  z = 3+4i,  r = 1/1000,
  A_n = 1000 n (5^n - Re z^n) - Im z^n      (integer LRS; roots 5, z, zbar, each of multiplicity 2)
      = 1000 * 5^n * ( n(1 - cos n theta) - r sin n theta ).

Claims checked here:
 1. A_n is an integer LRS of order 6 with characteristic polynomial (x-5)^2 (x^2-6x+25)^2, and A_n >= 0
    for n <= 300 (exact integers).
 2. Criterion (proved in the note): A_n < 0 iff  y = pi*{n alpha} lies in (0, pi/2) and n tan(y) < r,
    alpha = theta/(2 pi); since r < pi/2, the first n with A_n < 0 is a continued-fraction denominator q_k
    of alpha with q_k alpha - p_k > 0.
 3. High-precision search (mpmath, 12000 digits; re-run at 20000 agrees): the first such convergent is
    k = 5246, a 2678-digit q; A_n/(1000*5^n) is about -3.9e-2684 there.  So A_n >= 0 for all n < q_5246 and
    A_(q_5246) < 0: this instance is NOT positive, and its first negative term is at n = q_5246.
 4. Independent recomputation of A_n/5^n at n = q_5246 from theta = acos(3/5) (not atan2) and n*theta
    reduced mod 2 pi directly (not via p_k).
Needs mpmath (pip package; present in the sandbox). About 30 s at the default precision.
"""
import sys, hashlib
sys.set_int_max_str_digits(0)
import mpmath
fails = 0
# 1. exact small n
def cpow(z, n):
    w = (1, 0)
    for _ in range(n): w = (w[0]*z[0]-w[1]*z[1], w[0]*z[1]+w[1]*z[0])
    return w
A = []
for n in range(301):
    w = cpow((3, 4), n); A.append(1000*n*(5**n - w[0]) - w[1])
cp = [1]
for f in ([-5, 1], [-5, 1], [25, -6, 1], [25, -6, 1]):
    cp = [sum(cp[i]*f[j-i] for i in range(len(cp)) if 0 <= j-i < len(f)) for j in range(len(cp)+len(f)-1)]
coef = [-cp[i] for i in range(6)]
for n in range(6, 301):
    if A[n] != sum(coef[i]*A[n-6+i] for i in range(6)): fails += 1
neg = [n for n in range(301) if A[n] < 0]
print('1. recurrence (x-5)^2(x^2-6x+25)^2 reproduces A_n for n <= 300:', fails == 0, '; negative terms n <= 300:', neg)
fails += bool(neg)
# 3. search
D = int(sys.argv[1]) if len(sys.argv) > 1 else 12000
mpmath.mp.dps = D; r = mpmath.mpf(1)/1000
alpha = mpmath.atan2(4, 3)/(2*mpmath.pi)
x = 1/alpha; p0, q0, p1, q1 = 1, 0, 0, 1; k = 0; hit = None
while len(str(q1)) < D//2 - 100:
    ai = int(mpmath.floor(x)); x = 1/(x - ai); k += 1
    p0, q0, p1, q1 = p1, q1, ai*p1 + p0, ai*q1 + q0
    d = q1*alpha - p1
    if d > 0 and q1*mpmath.tan(mpmath.pi*d) < r: hit = (k, q1, d); break
if not hit: print('3. no failure found at this precision'); sys.exit(1)
k, q, d = hit
val = q*(1 - mpmath.cos(2*mpmath.pi*d)) - r*mpmath.sin(2*mpmath.pi*d)
print(f'3. first convergent failure: k = {k}, q has {len(str(q))} digits (sha256 {hashlib.sha256(str(q).encode()).hexdigest()[:16]}), A_q/(1000*5^q) = {mpmath.nstr(val, 12)}')
fails += not (k == 5246 and len(str(q)) == 2678 and val < 0)
# 4. independent recomputation
mpmath.mp.dps = D + 2000
th = mpmath.acos(mpmath.mpf(3)/5); ang = mpmath.fmod(q*th, 2*mpmath.pi)
val2 = q*(1 - mpmath.cos(ang)) - (mpmath.mpf(1)/1000)*mpmath.sin(ang)
print('4. independent value from acos(3/5) and q*theta mod 2pi:', mpmath.nstr(val2, 12), '; relative agreement:', mpmath.nstr(abs(val2/val - 1), 3))
fails += not (val2 < 0 and abs(val2/val - 1) < mpmath.mpf(10)**-50)
print('ALL PASS' if fails == 0 else f'{fails} FAILURES'); sys.exit(1 if fails else 0)
