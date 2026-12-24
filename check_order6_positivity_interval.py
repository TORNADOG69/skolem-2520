#!/usr/bin/env python3
"""Interval-arithmetic certificate (mpmath.iv) for PR #36's instance
A_n = 1000 n (5^n - Re (3+4i)^n) - Im (3+4i)^n.

Every partial quotient of alpha = arg(3+4i)/(2 pi) up to k = 5246 is certified (both ends of the
interval for the complete quotient have the same floor). For every A-side convergent (q alpha - p > 0)
before k = 5246, q*pi*d > 1/1000 is certified (tan t > t), so none fails. At k = 5246,
q*(t + t^3) < 1/1000 with t = pi*d (tan t < t + t^3 for 0 < t < 1), and the interval for
A_q/(1000*5^q) = q(1 - cos 2 pi d) - (1/1000) sin 2 pi d lies below 0.  With the Legendre argument of
the note, this proves: A_n >= 0 for n < q_5246 and A_(q_5246) < 0.
About 30 s.
"""
import sys
sys.set_int_max_str_digits(0)
import mpmath
from mpmath import iv
iv.dps = 12000
alpha = iv.atan2(iv.mpf(4), iv.mpf(3))/(2*iv.pi)
r = iv.mpf(1)/1000
x = 1/alpha; p0, q0, p1, q1 = 1, 0, 0, 1; k = 0
while True:
    lo, hi = int(mpmath.floor(x.a)), int(mpmath.floor(x.b))
    assert lo == hi, f'partial quotient {k+1} not certified'
    ai = lo; k += 1
    p0, q0, p1, q1 = p1, q1, ai*p1 + p0, ai*q1 + q0
    d = q1*alpha - p1
    assert d.a > 0 or d.b < 0, f'sign of q alpha - p undecided at {k}'
    if d.a > 0:
        t = iv.pi*d
        assert t.b < 1
        if (q1*(t + t**3)).b < r.a: break
        assert (q1*t).a > r.b, f'A-side convergent {k} undecided'
    x = 1/(x - ai)
v = q1*(1 - iv.cos(2*iv.pi*d)) - r*iv.sin(2*iv.pi*d)
ok = k == 5246 and len(str(q1)) == 2678 and v.b < 0
print(f'certified first A-side failure at k = {k} (q has {len(str(q1))} digits); '
      f'A_q/(1000*5^q) in [{mpmath.nstr(mpmath.mpf(v.a), 8)}, {mpmath.nstr(mpmath.mpf(v.b), 8)}]')
print('ALL PASS' if ok else 'FAIL'); sys.exit(0 if ok else 1)
