"""Checker for Survey-Order10-Positivity-Range-2026-12-14.md (survey eq. (16), order-10 Positivity instance).
Needs mpmath. Run: python3 -I check_survey_order10_positivity.py
Checks the definition, the factored form, exact positivity for n < 400, and rechecks every index in
survey_order10_flags_1e11.txt with 80-digit arithmetic. The scan itself is scan_survey_order10.py (numpy).
"""
import mpmath, os, time
T0 = time.time()
mpmath.mp.dps = 80
def gm(a, b): return (a[0]*b[0] - a[1]*b[1], a[0]*b[1] + a[1]*b[0])
X, Y = (-4, 7), (8, 1)
assert gm((1, 2), (2, 3)) == X and gm((1, 2), (2, -3)) == Y

# 1. definition: closed form, initial values, recurrence
INIT = [35, 574, 34592, 8999992, 115734548, 5682747424, 1837938758372, 13061285121472, 397924220049188, 290333397927490624]
C = [-1, -378, 749576, -2333386, 55996590, -205750047100, 856834394000, 13815580471875, 20682499470546875, -41423825675781250]
x = y = p1 = p2 = (1, 0); u = []
for n in range(400):
    w = 2*x[0] + 4*y[0]
    # the survey's four-term form: (1+2i)(2+3i), its conjugate, and twice (1-2i)(2+3i) and its conjugate
    assert w == 2*gm(p1, p2)[0] + 4*gm(p1, (p2[0], -p2[1]))[0]
    # 2. factored form w_n = 2(3 R1 R2 + I1 I2) with (1+2i)^n = R1 + i I1, (2+3i)^n = R2 + i I2
    assert w == 2*(3*p1[0]*p2[0] + p1[1]*p2[1])
    u.append(w*w - 2**n)
    x, y, p1, p2 = gm(x, X), gm(y, Y), gm(p1, (1, 2)), gm(p2, (2, 3))
assert u[:10] == INIT
assert all(u[n+10] == sum(C[i]*u[n+9-i] for i in range(10)) for n in range(390))
print("1. closed form, u_0..u_9 and the order-10 recurrence match the survey: ok")
print("2. factored form w_n = 2(3 R1 R2 + I1 I2) for n < 400: ok")
assert all(v > 0 for v in u)
print("3. exact: u_n > 0 for 0 <= n < 400: ok")

# 4. recheck the flagged indices from the scan of [0, 10^11)
th1, th2 = mpmath.atan2(7, -4), mpmath.atan2(1, 8)
here = os.path.dirname(os.path.abspath(__file__))
fl = [int(s) for s in open(os.path.join(here, "survey_order10_flags_1e11.txt")).read().split()]
worst = None
for n in fl:
    if n < 400: continue
    g = abs(mpmath.cos(n*th1) + 2*mpmath.cos(n*th2))
    thr = mpmath.mpf(2)**(n/2) / (2*mpmath.mpf(65)**(n/2))
    assert g > thr * 10**10, n
    if worst is None or g < worst[0]: worst = (g, n)
print(f"4. {len(fl)} flagged indices rechecked at 80 digits, all far above the threshold; "
      f"smallest |g| = {mpmath.nstr(worst[0], 4)} at n = {worst[1]}: ok")
# 5. the scan's error budget: |computed g - g| <= 3*2*pi*(n/2^64 + 2^-53) + float rounding, for n < 10^11
eb = 3*2*mpmath.pi*(mpmath.mpf(10)**11/2**64 + mpmath.mpf(2)**-53) + 1e-14
assert eb < 1.1e-7 and 1e-6 - eb > 8.9e-7
print(f"5. scan error budget {mpmath.nstr(eb, 3)} < 1.1e-7, so unflagged indices have |g| > 8.9e-7: ok")
print(f"All checks passed. ({time.time() - T0:.0f} s)")
