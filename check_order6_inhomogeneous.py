"""Order-6 inhomogeneous single-angle instance (Dec 24).
V_n = R*n*(13*5^n + Re(beta z^n)) - Im(beta z^n), z = 3+4i, beta = 5+12i = (3+2i)^2.
Finds a negative term by Ostrowski's inhomogeneous expansion, certifies it with mpmath.iv,
and checks the R = 10 witness exactly in integers.  Runs in about a minute."""
import sys; sys.set_int_max_str_digits(0)
import mpmath
from mpmath import iv

def ostrowski_negative(R, D):
    mpmath.mp.dps = D
    th = mpmath.atan2(4, 3); ph = mpmath.atan2(12, 5)
    alpha = th/(2*mpmath.pi); b0 = (ph - mpmath.pi)/(2*mpmath.pi)
    g = lambda n: n*(1+mpmath.cos(n*th+ph)) - mpmath.sin(n*th+ph)/R
    qs, ths = [1], [alpha]
    p_prev, q_prev, p, q = 1, 0, 0, 1
    z = 1/alpha
    while q < 10**(D//2 - 50):
        ai = int(mpmath.floor(z)); z = 1/(z-ai)
        p_prev, q_prev, p, q = p, q, ai*p+p_prev, ai*q+q_prev
        qs.append(q); ths.append(q*alpha-p)
    c = (-b0) % 1
    rho = c if c < 1-alpha else c-1
    n = 0
    for k in range(len(qs)-1):
        t = ths[k]; b = int(mpmath.floor(rho/t)) if rho/t > 0 else 0
        rho -= b*t; n += b*qs[k]
        for cand in (n, n+qs[k+1], n-qs[k+1], n+qs[k], n-qs[k]):
            if cand > 0 and g(cand) < 0:
                return cand
    return None

def certify(N, R):
    iv.dps = 2*len(str(N)) + 150
    th = iv.atan2(4, 3); ph = iv.atan2(12, 5)
    v = N*(1+iv.cos(N*th+ph)) - iv.sin(N*th+ph)/R
    return v.b < 0

def exact_negative(N, R):
    def mul(a, b): return (a[0]*b[0]-a[1]*b[1], a[0]*b[1]+a[1]*b[0])
    r, zz, m = (1, 0), (3, 4), N
    while m:
        if m & 1: r = mul(r, zz)
        zz = mul(zz, zz); m >>= 1
    w = mul((5, 12), r)
    return R*N*(13*5**N + w[0]) - w[1] < 0

ok = True
N10 = ostrowski_negative(10, 200)
print('R=10: witness', N10, 'interval-negative', certify(N10, 10), 'exact-negative', exact_negative(N10, 10))
ok &= N10 == 1335069 and certify(N10, 10) and exact_negative(N10, 10)
N1000 = ostrowski_negative(1000, 2000)
stored = int(open('order6_inhom_witness_R1000.txt').read())
print('R=1000: witness digits', len(str(N1000)), 'matches stored', N1000 == stored, 'interval-negative', certify(N1000, 1000))
ok &= N1000 == stored and certify(N1000, 1000)
# zeros (note §8): any zero has n <= 2 log_5(R^2 n^2 + 1); check every n up to 80 exactly
import math
def V(n, R):
    def mul(a, b): return (a[0]*b[0]-a[1]*b[1], a[0]*b[1]+a[1]*b[0])
    r = (1, 0)
    for _ in range(n): r = mul(r, (3, 4))
    w = mul((5, 12), r)
    return R*n*(13*5**n + w[0]) - w[1]
for R in (10, 1000):
    bound = max(n for n in range(1, 200) if n <= 2*math.log(R*R*n*n+1, 5))
    zero_free = all(V(n, R) != 0 for n in range(0, 81))
    print('R=%d: zero bound n <= %d, no zero for 0 <= n <= 80: %s' % (R, bound, zero_free))
    ok &= bound <= 80 and zero_free
ok &= (3+2j)**2 == 5+12j and (2+1j)**2 == 3+4j
print('ALL PASS' if ok else 'FAIL')
