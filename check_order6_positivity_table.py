#!/usr/bin/env python3
"""Interval certificates (mpmath.iv) for a small table of Ouaknine-Worrell order-6 instances
  A^(+-)_n = 1000 n (c^n - Re z^n) -+ Im z^n,   z = a + bi, |z| = c, r = 1/1000.
'A' (minus sign) fails first at an A-side convergent (q alpha - p > 0), 'B' (plus sign) at a B-side one
(q alpha - p < 0); alpha = arg(z)/(2 pi). Same Legendre argument as the note (r < pi/2).
For each row: certify all partial quotients, certify q*pi*|d| > r at every earlier same-side convergent,
certify q*(t + t^3) < r at the claimed one, and the sign of the value.  About 1-2 minutes in all.
"""
import sys
sys.set_int_max_str_digits(0)
import mpmath
from mpmath import iv
ROWS = [  # (a, b, c, side, k, digits of q)
    (3, 4, 5, 'A', 5246, 2678), (3, 4, 5, 'B', 4805, 2450),
    (5, 12, 13, 'A', 8000, 4112), (5, 12, 13, 'B', 805, 411),
    (8, 15, 17, 'A', 3304, 1666), (8, 15, 17, 'B', 911, 449),
    (7, 24, 25, 'A', 4752, 2450), (7, 24, 25, 'B', 43, 20),
    (20, 21, 29, 'A', 4412, 2275), (20, 21, 29, 'B', 435, 223)]
def certify(a, b, side, D):
    iv.dps = D
    alpha = iv.atan2(iv.mpf(b), iv.mpf(a))/(2*iv.pi); r = iv.mpf(1)/1000
    x = 1/alpha; p0, q0, p1, q1 = 1, 0, 0, 1; k = 0
    while True:
        lo, hi = int(mpmath.floor(x.a)), int(mpmath.floor(x.b)); assert lo == hi, 'precision'
        k += 1; p0, q0, p1, q1 = p1, q1, lo*p1 + p0, lo*q1 + q0
        d = q1*alpha - p1; assert d.a > 0 or d.b < 0
        mine = (d.a > 0) if side == 'A' else (d.b < 0)
        if mine:
            t = iv.pi*abs(d); assert t.b < 1
            if (q1*(t + t**3)).b < r.a:
                sgn = -1 if side == 'A' else 1
                v = q1*(1 - iv.cos(2*iv.pi*d)) + sgn*r*iv.sin(2*iv.pi*d)
                return k, len(str(q1)), v.b < 0
            assert (q1*t).a > r.b, 'undecided'
        x = 1/(x - lo)
fails = 0
for a, b, c, side, k0, dig in ROWS:
    k, dg, neg = certify(a, b, side, max(2000, 2*dig + 3000))
    ok = (k, dg, neg) == (k0, dig, True); fails += not ok
    print(f'z = {a}+{b}i (|z| = {c}), side {side}: first negative term at q_{k} ({dg} digits), certified: {ok}')
print('ALL PASS' if fails == 0 else f'{fails} FAILURES'); sys.exit(1 if fails else 0)
