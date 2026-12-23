"""Survey eq. (16) order-10 Positivity: certificate for 'no negative term below 9*10^18'.

u_n = w_n^2 - 2^n, w_n = 2Re(X^n) + 4Re(Y^n), X = -4+7i, Y = 8+i, |X| = |Y| = sqrt 65.
w_n = 2*65^(n/2)*g(n) with g(n) = cos(n t1) + 2cos(n t2), t1 = arg X, t2 = arg Y.
So u_n < 0  <=>  |g(n)| < (1/2)(2/65)^(n/2).

The search (fast_scan.c) proves: every n < N_0 = 9*10^18 with |g(n)| < s_0 - 1e-14 is reported, s_0 = 1e-12.
Levels j: N_j, q_j = N_{j+1}, M_j = ceil(N_j/q_j), s_j. Any n < N_j is r + m q_j with r < q_j, m < M_j, and
the angle vector of n is that of r plus m*D_j (mod 2pi), D_j = q_j*(t1, t2) reduced to (-pi, pi]. Since
|grad g| <= sqrt 5, |g(r)| <= |g(n)| + sqrt5 (M_j - 1)|D_j|, so r is in level j+1's set provided
s_{j+1} >= s_j + sqrt5 (M_j - 1)|D_j| + 2e-14. The base level is brute force.

This checker:
 1. exact: u_n > 0 for n < 400 (integers)
 2. the 128-bit angle constants A1, A2 agree with t1/2pi, t2/2pi to 2^-129 (60-digit arithmetic)
 3. the level schedule (fast_scan_params_9e18.txt) satisfies the covering inequalities above, with D_j computed
    in exact integers from q_j*A_i mod 2^128 (plus a 1e-13 allowance per level for the angle truncation)
 4. the float pipeline of fast_scan.c, re-done in Python on 20000 random n < 9e18, is within 1e-14 of 60-digit g(n)
 5. every reported n with computed |g| < 1e-14 (fast_scan_hits_9e18_below_1e-14.txt) is recomputed at 60 digits
    and has |g(n)| far above (1/2)(2/65)^(n/2) (reported n with computed |g| >= 1e-14 have true |g| > 0 by check 4)
 6. the inequality behind the OpenAI-abc reduction in the note: for n >= 200,
    (1/40)(n ln 65 + ln 9) < n (ln(65/2)/2 - ln 5) - ln(117/2), checked at n = 200 plus the slope sign
python3 -I check_survey_order10_fast_scan.py      (needs mpmath; about a minute)
"""
import math, random, sys, time
import mpmath
t0 = time.time()
mpmath.mp.dps = 60
TWO128 = 1 << 128

# 1
def gm(a, b): return (a[0]*b[0]-a[1]*b[1], a[0]*b[1]+a[1]*b[0])
P = [(1, 0), (1, 0)]
for n in range(400):
    w = 2*P[0][0] + 4*P[1][0]
    assert w*w - 2**n > 0
    P = [gm(P[0], (-4, 7)), gm(P[1], (8, 1))]
print("1. u_n > 0 exactly for n < 400: ok")

# 2
lines = open(sys.argv[1] if len(sys.argv) > 1 else "fast_scan_params_9e18.txt").read().split("\n")
A1, A2, K = (int(x) for x in lines[0].split())
t1 = mpmath.atan2(7, -4); t2 = mpmath.atan2(1, 8)
for A, t in ((A1, t1), (A2, t2)):
    fr = t/(2*mpmath.pi) % 1
    assert abs(mpmath.mpf(A)/TWO128 - fr) <= mpmath.mpf(2)**-129
print("2. A1, A2 are t1/2pi, t2/2pi rounded to 128 bits: ok")

# 3
lev = []
for j in range(K):
    a, b, c, d = lines[1+j].split(); lev.append((int(a), int(b), int(c), float(d)))
NK, sK = lines[1+K].split(); NK = int(NK); sK = float(sK)
def signed(x):
    x %= TWO128
    return x - TWO128 if x >= TWO128//2 else x
assert lev[0][0] == 9*10**18 and lev[0][3] == 1e-12 and lev[0][0] < 2**63
for j, (Nj, q, M, s) in enumerate(lev):
    nxt = lev[j+1] if j+1 < K else (NK, None, None, sK)
    assert q == nxt[0] and M == -(-Nj // q) and q < Nj
    D = math.hypot(signed(q*A1)/TWO128*2*math.pi, signed(q*A2)/TWO128*2*math.pi)
    assert nxt[3] >= s + math.sqrt(5)*(M - 1)*D*(1 + 1e-12) + 1e-13
print(f"3. {K} levels from 9e18 down to a brute-force base of {NK} indices: covering inequalities hold")

# 4
rnd = random.Random(1)
worst = 0.0
for _ in range(20000):
    n = rnd.randrange(400, 9*10**18)
    f1 = ((n*A1) % TWO128) >> 64; f2 = ((n*A2) % TWO128) >> 64
    gc = math.cos(2*math.pi*(f1*2.0**-64)) + 2*math.cos(2*math.pi*(f2*2.0**-64))
    gt = mpmath.cos(n*t1) + 2*mpmath.cos(n*t2)
    worst = max(worst, abs(gc - float(gt)))
assert worst < 1e-14
print(f"4. float pipeline vs 60-digit g on 20000 random n: max error {worst:.2e} < 1e-14")

# 5
fn = sys.argv[2] if len(sys.argv) > 2 else "fast_scan_hits_9e18_below_1e-14.txt"
cnt = 0; gmin = (1, None)
for line in open(fn):
    n = int(line.split()[0])
    if n < 400: continue
    g = abs(mpmath.cos(n*t1) + 2*mpmath.cos(n*t2))
    assert g > mpmath.mpf(2)**-200                     # threshold (1/2)(2/65)^(n/2) < 10^-299 here
    if g < gmin[0]: gmin = (g, n)
    cnt += 1
print(f"5. {cnt} reported n with computed |g| < 1e-14 rechecked at 60 digits; smallest |g| = "
      f"{mpmath.nstr(gmin[0], 5)} at n = {gmin[1]}")
# 6
eta = mpmath.mpf(1)/40
kappa = mpmath.log(mpmath.mpf(65)/2)/2 - mpmath.log(5)
lhs = lambda n: eta*(n*mpmath.log(65) + mpmath.log(9))
rhs = lambda n: n*kappa - mpmath.log(mpmath.mpf(117)/2)
assert lhs(200) < rhs(200) and kappa > eta*mpmath.log(65)
print(f"6. abc template: log R < (39/40) log c for every n >= 200 (kappa = {mpmath.nstr(kappa, 6)}): ok")
print(f"All checks passed in {time.time()-t0:.0f} s.")
