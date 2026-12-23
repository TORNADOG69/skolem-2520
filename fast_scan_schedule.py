"""Builds the level schedule for fast_scan.c (survey eq. (16) order-10 Positivity).

Usage: python3 -I fast_scan_schedule.py N s0 params.txt
e.g.   python3 -I fast_scan_schedule.py 9e18 1e-12 params.txt   (reproduces fast_scan_params_9e18.txt)

A1, A2 are arg(-4+7i)/2pi and arg(8+i)/2pi rounded to 128 bits. Each level picks a simultaneous approximation q
(from a small LLL) minimising M*q*(s + sqrt5 (M-1)|D|); the next threshold is s + sqrt5 (M-1)|D| + 2e-13.
Param file: "A1 A2 K", then K lines "N_j q_j M_j s_j", then "N_K s_K" (brute-force base and its threshold).
"""
import mpmath, math, sys, itertools
from fractions import Fraction as F
mpmath.mp.dps = 80
TWO128 = 1 << 128
def angle_frac(z):
    t = mpmath.arg(z) / (2*mpmath.pi)
    if t < 0: t += 1
    return int(mpmath.nint(t * TWO128)) % TWO128
A1 = angle_frac(mpmath.mpc(-4, 7)); A2 = angle_frac(mpmath.mpc(8, 1))

def lll(B, delta=F(3, 4)):
    B = [list(b) for b in B]; n = len(B)
    def dot(u, v): return sum(x*y for x, y in zip(u, v))
    def gs():
        Bs = []; mu = [[F(0)]*n for _ in range(n)]
        for i in range(n):
            v = [F(x) for x in B[i]]
            for j in range(i):
                mu[i][j] = F(dot(B[i], Bs[j])) / dot(Bs[j], Bs[j])
                v = [a - mu[i][j]*b for a, b in zip(v, Bs[j])]
            Bs.append(v)
        return Bs, mu
    Bs, mu = gs(); k = 1
    while k < n:
        for j in range(k-1, -1, -1):
            r = round(mu[k][j])
            if r:
                B[k] = [a - r*b for a, b in zip(B[k], B[j])]
                Bs, mu = gs()
        if dot(Bs[k], Bs[k]) >= (delta - mu[k][k-1]**2) * dot(Bs[k-1], Bs[k-1]): k += 1
        else:
            B[k], B[k-1] = B[k-1], B[k]; Bs, mu = gs(); k = max(k-1, 1)
    return B

def signed(x):
    x %= TWO128
    return x - TWO128 if x >= TWO128 // 2 else x

def candidates(Q):
    out = []
    for scale in (0.25, 1.0, 4.0):
        Qs = Q*scale
        alpha = max(1, int(TWO128 / Qs**1.5))
        B = lll([(alpha, A1, A2), (0, TWO128, 0), (0, 0, TWO128)])
        for c in itertools.product(range(-3, 4), repeat=3):
            v = [sum(ci*b[k] for ci, b in zip(c, B)) for k in range(3)]
            q = abs(v[0] // alpha)
            if q: out.append(q)
    return set(out)

def delta(q):
    d1 = signed(q*A1) / TWO128 * 2*math.pi; d2 = signed(q*A2) / TWO128 * 2*math.pi
    return d1, d2

def schedule(N, s0, base=2*10**6, eps=1e-13):
    levels = []; Nj = N; s = s0
    while Nj > base:
        best = None
        for q in candidates(Nj / 3):
            if q >= Nj or q < Nj // 200: continue
            d1, d2 = delta(q); M = -(-Nj // q)
            add = math.sqrt(5) * (M - 1) * math.hypot(d1, d2)
            cost = M * q * (s + add)
            if best is None or cost < best[0]: best = (cost, q, M, d1, d2, add)
        _, q, M, d1, d2, add = best
        levels.append((Nj, q, M, s))
        s = s + add + 2*eps
        Nj = q
    return levels, Nj, s

if __name__ == "__main__":
    N = int(float(sys.argv[1])); s0 = float(sys.argv[2]); fn = sys.argv[3]
    lv, NK, sK = schedule(N, s0)
    est = 0
    with open(fn, "w") as f:
        f.write(f"{A1} {A2} {len(lv)}\n")
        for (Nj, q, M, s) in lv:
            f.write(f"{Nj} {q} {M} {s!r}\n")
            print("N=%.3e q=%.3e M=%d s=%.3e" % (Nj, q, M, s))
        f.write(f"{NK} {sK!r}\n")
    print("base", NK, "sK %.3e" % sK)
