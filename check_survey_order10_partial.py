"""Checker for the order-10 Positivity partial results (survey eq. 16).

u_n = w_n^2 - 2^n, w_n = X^n + Xb^n + 2Y^n + 2Yb^n, X = (1+2i)(2+3i), Y = (1+2i)(2-3i).
alpha = X/Yb = (1+2i)/(1-2i), beta = Xb/Yb = (2-3i)/(2+3i), and
w_n = Yb^n * f(alpha^n, beta^n) with f(x, y) = x + y + 2xy + 2.

Sections:
 1. the identity and u_0..u_9 (exact integers)
 2. torsion points of f = 0 (Beukers-Smyth, exact) plus a brute-force cross-check
 3. alpha, beta multiplicatively independent, so alpha^3 beta, alpha beta^3, alpha beta
    are not roots of unity (the Baker forms in Theorem P2 are nonzero)
 4. the Taylor bound |f - i(a u + b v)| <= 2.5 (u^2 + v^2) at each torsion point
 5. every residue class mod M (M <= 30) gets |f| below 1e-3 for some n < 2*10^6
 6. the 34,357 near misses below 10^11 (PR #22): distance to the torsion points,
    and min |f| * n (the size a Lang-type bound would predict)
Needs sympy, numpy, mpmath.  python3 -I check_survey_order10_partial.py
"""
import sys, time, random, cmath, math
import numpy as np
import mpmath as mp
import sympy as sp

t0 = time.time()

def gmul(a, b): return (a[0]*b[0]-a[1]*b[1], a[0]*b[1]+a[1]*b[0])
def gpow(a, n):
    r = (1, 0)
    for _ in range(n): r = gmul(r, a)
    return r

X, Xb, Y, Yb = (-4, 7), (-4, -7), (8, 1), (8, -1)
assert gmul((1,2),(2,3)) == X and gmul((1,2),(2,-3)) == Y

# 1. identity and first terms
want = [35, 574, 34592, 8999992, 115734548, 5682747424, 1837938758372,
        13061285121472, 397924220049188, 290333397927490624]
for n in range(60):
    w = gpow(X,n)[0]+gpow(Xb,n)[0]+2*gpow(Y,n)[0]+2*gpow(Yb,n)[0]
    assert gpow(X,n)[1]+gpow(Xb,n)[1]+2*gpow(Y,n)[1]+2*gpow(Yb,n)[1] == 0
    u = w*w - 2**n
    if n < 10: assert u == want[n], (n, u)
    # w_n = Yb^n f(alpha^n, beta^n): multiply out with exact rationals in Q(i)
    x, yy = sp.Rational(1), sp.Rational(1)
    a = ((1+2*sp.I)/(1-2*sp.I))**n; b = ((2-3*sp.I)/(2+3*sp.I))**n
    if n < 25:
        lhs = sp.nsimplify(sp.expand((8-sp.I)**n*(a+b+2*a*b+2)))
        assert sp.simplify(lhs - w) == 0
print("1. identity w_n = Yb^n f(alpha^n, beta^n) and u_0..u_9: ok")

# 2. torsion points
x, y = sp.symbols('x y')
f = x + y + 2*x*y + 2
assert sp.Poly(f, x, y).is_irreducible
subs = [{x:-x},{y:-y},{x:-x,y:-y},{x:x**2,y:y**2},{x:-x**2,y:y**2},{x:x**2,y:-y**2},{x:-x**2,y:-y**2}]
found = set()
def is_root_of_unity(z):
    mpz = sp.minimal_polynomial(z, x)
    d = sp.degree(mpz, x)
    return any(sp.Poly(mpz, x) == sp.Poly(sp.cyclotomic_poly(N, x), x)
               for N in range(1, 4*d*d+10))
for s in subs:
    g = sp.expand(f.subs(s, simultaneous=True))
    r = sp.Poly(sp.resultant(f, g, y), x)
    assert not r.is_zero
    for fac, _ in sp.factor_list(r.as_expr())[1]:
        for xr in sp.solve(fac, x):
            for yr in sp.solve(f.subs(x, xr), y):
                if sp.simplify(g.subs({x: xr, y: yr})) != 0: continue
                if is_root_of_unity(xr) and is_root_of_unity(yr):
                    zx, zy = complex(sp.N(xr)), complex(sp.N(yr))
                    found.add((round(zx.real, 9), round(zx.imag, 9), round(zy.real, 9), round(zy.imag, 9)))
w3 = cmath.exp(2j*math.pi/3)
TORS = [(-1, 1), (1, -1), (w3, w3), (w3.conjugate(), w3.conjugate())]
expect = {(round(a.real,9)+0.0, round(a.imag,9)+0.0, round(b.real,9)+0.0, round(b.imag,9)+0.0)
          for a, b in [(complex(p), complex(q)) for p, q in TORS]}
found = {tuple(v+0.0 for v in t) for t in found}
assert found == expect, found
# brute force: x a root of unity of order N <= 600, is y?
bf = set()
for N in range(1, 601):
    for k in range(N):
        if math.gcd(k, N) != 1: continue
        zx = cmath.exp(2j*math.pi*k/N)
        zy = -(zx+2)/(1+2*zx)
        ang = cmath.phase(zy)/(2*math.pi)
        # zy is a root of unity of order dividing 2*lcm stuff; test small denominators
        for M in range(1, 1201):
            if abs(ang*M - round(ang*M)) < 1e-9:
                bf.add((N, M)); break
assert bf == {(1, 2), (2, 1), (3, 3)}, bf
print("2. torsion points of f = 0: exactly (-1,1), (1,-1), (w,w), (w^2,w^2) [Beukers-Smyth, exact; brute force to order 600 agrees]")

# 3. independence: exponent vectors over the primes 1+2i, 1-2i, 2+3i, 2-3i
va = (1, -1, 0, 0); vb = (0, 0, -1, 1)   # alpha=(1+2i)/(1-2i), beta=(2-3i)/(2+3i)
M = sp.Matrix([va, vb]); assert M.rank() == 2
for (p, q) in [(3, 1), (1, 3), (1, 1), (3, 3)]:
    v = [p*va[j] + q*vb[j] for j in range(4)]
    assert any(v)
print("3. alpha, beta multiplicatively independent; alpha^3 beta, alpha beta^3, alpha beta not roots of unity: ok")

# 4. Taylor bound
rnd = random.Random(1)
COEF = []
for (x0, y0) in TORS:
    x0, y0 = complex(x0), complex(y0)
    a = x0*(1+2*y0); b = y0*(1+2*x0)
    COEF.append((a, b))
    for _ in range(100000):
        u = rnd.uniform(-1, 1)*10**rnd.uniform(-6, 0); v = rnd.uniform(-1, 1)*10**rnd.uniform(-6, 0)
        xx, yy = x0*cmath.exp(1j*u), y0*cmath.exp(1j*v)
        fv = xx + yy + 2*xx*yy + 2
        assert abs(fv - 1j*(a*u + b*v)) <= 2.5*(u*u + v*v) + 1e-15
assert abs(abs(COEF[0][0])-3) < 1e-12 and abs(abs(COEF[0][1])-1) < 1e-12
assert abs(abs(COEF[1][0])-1) < 1e-12 and abs(abs(COEF[1][1])-3) < 1e-12
assert abs(COEF[2][0]-COEF[2][1]) < 1e-12 and abs(abs(COEF[2][0])-3**0.5) < 1e-12
print("4. Taylor bound at the four torsion points (400,000 samples); linear parts 3u+v, u+3v, sqrt3(u+v), sqrt3(u+v): ok")

# 5. residue classes
mp.mp.dps = 40
ta = float(mp.arg(mp.mpc(1, 2)/mp.mpc(1, -2))); tb = float(mp.arg(mp.mpc(2, -3)/mp.mpc(2, 3)))
N5 = 2*10**6
n = np.arange(N5, dtype=np.float64)
A = np.exp(1j*np.mod(n*ta, 2*np.pi)); B = np.exp(1j*np.mod(n*tb, 2*np.pi))
F = np.abs(A + B + 2*A*B + 2)
worst = 0
for Mo in range(1, 31):
    for r in range(Mo):
        m = F[r::Mo][1:].min()
        worst = max(worst, m)
assert worst < 1e-3, worst
print(f"5. every class r mod M (M <= 30) has some n < 2*10^6 with |f| < {worst:.1e}: ok")

# 6. near misses below 10^11
fl = [int(s) for s in open('survey_order10_flags_1e11.txt').read().split()]
assert len(fl) == 34357
mp.mp.dps = 60
TA = mp.arg(mp.mpc(1, 2)/mp.mpc(1, -2)); TB = mp.arg(mp.mpc(2, -3)/mp.mpc(2, 3))
tors_ang = [(mp.pi, 0), (0, mp.pi), (2*mp.pi/3, 2*mp.pi/3), (-2*mp.pi/3, -2*mp.pi/3)]
def red(t): return t - 2*mp.pi*mp.nint(t/(2*mp.pi))
mind = (10.0, 0, 0, 0); best = (1e9, 0)
for k in fl:
    ua, vb_ = k*TA, k*TB
    xa, yb = mp.expj(ua), mp.expj(vb_)
    fv = abs(xa + yb + 2*xa*yb + 2)
    if fv*k < best[0]: best = (float(fv*k), k)
    for j, (p, q) in enumerate(tors_ang):
        uu, vv = red(ua-p), red(vb_-q)
        d = max(abs(uu), abs(vv))
        if d < mind[0]:
            a, b = COEF[j]
            lin = abs(a*complex(uu) + b*complex(vv))
            mind = (float(d), k, j, lin, float(fv))
d, k, j, lin, fv = mind
# Theorem P2's mechanism, seen at the closest approach: the linear form is as small as the
# quadratic remainder allows, |a u + b v| <= |f| + 2.5 (u^2 + v^2)
assert lin <= fv + 2.5*2*d*d
print(f"6. 34,357 near misses (n < 10^11): closest approach to a torsion point is {d:.2e} (angle), "
      f"n = {k}, point {j}; there |a u + b v| = {lin:.2e} <= |f| + 5 r^2 = {fv + 5*d*d:.2e}")
print(f"   min |f| * n over the near misses = {best[0]:.3f} at n = {best[1]}")
print(f"All checks passed in {time.time()-t0:.0f} s.")
