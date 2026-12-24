"""Order-10 two-angle repeated-root instance (Dec 24, note §9).
W_n = n*(2*65^n - Re z1^n - Re z2^n) - Im z1^n,  z1 = 16+63i, z2 = 33+56i  (|z1| = |z2| = 65).
Lemma: W_n <= 0 implies n*max(||n a1||, ||n a2||) <= pi/4, a_i = arg(z_i)/(2 pi).
This script enumerates, exactly, every n in [1, 2^J) with that property, by a lattice box
argument in each dyadic range [M, 2M), and evaluates W_n at each.  Usage: python3 ... [J]"""
import sys, itertools, mpmath
from sympy.polys.matrices import DomainMatrix
from sympy import ZZ
J = int(sys.argv[1]) if len(sys.argv) > 1 else 665
J0 = int(sys.argv[2]) if len(sys.argv) > 2 else 0   # optional start exponent, to run in chunks
mpmath.mp.dps = int(0.61*J) + 200          # K = 8 M^2 has about 0.6 J digits
A1REF = mpmath.atan2(63, 16)/(2*mpmath.pi); A2REF = mpmath.atan2(56, 33)/(2*mpmath.pi)
a1, a2 = A1REF, A2REF
def W(n):
    x1 = 2*mpmath.pi*n*a1; x2 = 2*mpmath.pi*n*a2
    return n*(2-mpmath.cos(x1)-mpmath.cos(x2)) - mpmath.sin(x1)
def dist(x): return abs(x - mpmath.nint(x))
s = 4; points = 0; cands = []; worst_floor_margin = mpmath.mpf(1)
for j in range(J0, J):
    M = 2**j; K = 8*M*M
    mpmath.mp.dps = int(0.61*j) + 120      # enough for K*a_i and n*a_i at this scale
    a1, a2 = +A1REF, +A2REF
    t1, t2 = K*a1, K*a2
    worst_floor_margin = min(worst_floor_margin, dist(t1+mpmath.mpf(1)/2), dist(t2+mpmath.mpf(1)/2)) if j > 3 else worst_floor_margin
    A1, A2 = int(mpmath.floor(t1)), int(mpmath.floor(t2))
    B = DomainMatrix([[ZZ(s), ZZ(A1), ZZ(A2)], [ZZ(0), ZZ(K), ZZ(0)], [ZZ(0), ZZ(0), ZZ(K)]], (3, 3), ZZ).lll().to_Matrix()
    Bi = B.inv()
    box = [2*M*s, 9*M, 9*M]      # |s n| < 2Ms ;  |n A_i - m_i K| <= K pi/(4M) + 2M < 9M
    ub = [int(sum(abs(Bi[i, k])*box[i] for i in range(3))) + 1 for k in range(3)]
    for u in itertools.product(*[range(-b, b+1) for b in ub]):
        v = [sum(u[k]*B[k, i] for k in range(3)) for i in range(3)]
        if v[0] % s: continue
        n = abs(v[0]//s)
        if not (M <= n < 2*M) or abs(v[1]) > 9*M or abs(v[2]) > 9*M: continue
        points += 1
        if n*max(dist(n*a1), dist(n*a2)) <= mpmath.pi/4:
            cands.append((n, W(n)))
ok = all(w > 0 for n, w in cands) and worst_floor_margin > mpmath.mpf(10)**(-50)
print('n in [2^%d, 2^%d): lattice points in boxes %d, candidates %d %s' % (J0, J, points, len(cands), [(n, mpmath.nstr(w, 5)) for n, w in cands]))
print('floor margin >', mpmath.nstr(worst_floor_margin, 3))
print('ALL PASS: W_n > 0 for 2^%d <= n < 2^%d' % (J0, J) if ok else 'FAIL')
