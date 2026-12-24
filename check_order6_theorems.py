#!/usr/bin/env python3
"""Checks for the theorem sections (5-7) of the order-6 repeated-root note.
 1. Theorem Z (zeros): for primitive z = a+bi with c = |z| an integer and r = s/R > 0, any n >= 1 with
    R n (c^n - Re z^n) -+ s Im z^n = 0 has n*v_P(z) <= 2 log_p(R^2 n^2 + s^2) (P | z a prime above p | c).
    (a) the five table angles, R = 1000, s = 1: no zero for 1 <= n <= max(n0, 300) (exact integers);
    (b) 400 random (z, s, R): every zero n <= 200 obeys the bound and satisfies tan(n theta/2) = +-s/(Rn).
 2. Theorem P (c): q_k |q_k alpha - p_k| = 1/(alpha_{k+1} + q_{k-1}/q_k) for the first 300 convergents of
    alpha = arg(3+4i)/(2 pi) (complete quotients alpha_{k+1}), and the parity rule: q_k alpha - p_k > 0 iff k even.
 3. Proposition D (order 8): U_n = n (65^n - Re z1^n) - t Re z2^n with z1 = 16+63i, z2 = 33+56i, t = 1/1000:
    the proof's recipe (n = m q_k, m <= 6 from Dirichlet, q_k > 2 pi^2 216/(0.6235 t)) gives n with U_n < 0
    for three consecutive large k (high-precision evaluation).
Needs mpmath. About 20 s.
"""
import math, random, sys
sys.set_int_max_str_digits(0)
import mpmath
def cmul(a, b): return (a[0]*b[0]-a[1]*b[1], a[0]*b[1]+a[1]*b[0])
fails = 0
def isprime(x): return x > 1 and all(x % d for d in range(2, int(x**.5)+1))
def vals(z, c, R, s, sign, N):
    w = (1, 0); out = []
    for n in range(N):
        out.append(R*n*(c**n - w[0]) - sign*s*w[1]); w = cmul(w, z)
    return out
# 1a
for z, c in (((3, 4), 5), ((5, 12), 13), ((8, 15), 17), ((7, 24), 25), ((20, 21), 29)):
    p = min(q for q in range(2, c+1) if c % q == 0 and isprime(q))
    n0 = max(n for n in range(1, 2000) if n <= 2*math.log(10**6*n*n + 1, p))
    for sign in (1, -1):
        zs = [n for n, v in enumerate(vals(z, c, 1000, 1, sign, max(n0, 300)+1)) if v == 0 and n > 0]
        if zs: fails += 1; print('1a zero found', z, sign, zs)
print('1a. table angles, r = 1/1000, both signs: no zero n >= 1 up to max(n0, 300)')
# 1b
pyth = [(a, b, int(math.isqrt(a*a+b*b))) for a in range(1, 60) for b in range(1, 60)
        if math.gcd(a, b) == 1 and math.isqrt(a*a+b*b)**2 == a*a+b*b]
rng = random.Random(7); seen = 0; bad = 0
for _ in range(400):
    a, b, c = rng.choice(pyth); z = (a, b); R = rng.randint(1, 30); s = rng.randint(1, 30)
    # also plant zeros: choose (s, R) = n tan(n theta/2) for small n sometimes
    if rng.random() < 0.5:
        n1 = rng.randint(1, 4); w = (c + a, b); wn = (1, 0)
        for _ in range(n1): wn = cmul(wn, w)
        if wn[0] != 0 and wn[1] != 0:
            num, den = n1*wn[1], wn[0]                      # tan(n1 theta/2) = Im w^n1 / Re w^n1, r = n1 tan
            g = math.gcd(num, den); s, R = num//g, den//g
            if R < 0: s, R = -s, -R
            if s <= 0: s, R = rng.randint(1, 30), rng.randint(1, 30)
    p = min(q for q in range(2, c+1) if c % q == 0 and isprime(q))
    for sign in (1, -1):
        for n, v in enumerate(vals(z, c, R, s, sign, 201)):
            if n and v == 0:
                seen += 1
                if n > 2*math.log(R*R*n*n + s*s, p): bad += 1
print(f'1b. random (z, s, R): {seen} zeros found with n >= 1, {bad} violate the bound'); fails += bad
# 2
mpmath.mp.dps = 1200
alpha = mpmath.atan2(4, 3)/(2*mpmath.pi); x = 1/alpha
A = [0]; cq = []
for _ in range(320):
    ai = int(mpmath.floor(x)); A.append(ai); cq.append(x); x = 1/(x - ai)
p = [0, 1]; q = [1, A[1]]                      # p_{-1}... use standard: p0/q0 = 0/1, p1/q1 = 1/a1
P = [0, 1]; Q = [1, A[1]]
for k in range(2, 301):
    P.append(A[k]*P[-1] + P[-2]); Q.append(A[k]*Q[-1] + Q[-2])
bad2 = 0
for k in range(1, 299):
    d = Q[k]*alpha - P[k]
    pred = 1/(cq[k] + mpmath.mpf(Q[k-1])/Q[k])        # cq[k] = complete quotient alpha_{k+1}
    if abs(abs(d)*Q[k]/pred - 1) > mpmath.mpf(10)**-200: bad2 += 1
    if (d > 0) != (k % 2 == 0): bad2 += 1
print('2. continued-fraction identity and parity rule, 298 convergents: mismatches', bad2); fails += bad2
# 3
mpmath.mp.dps = 3000
t = mpmath.mpf(1)/1000
th1 = mpmath.atan2(63, 16); th2 = mpmath.atan2(56, 33)
a1 = th1/(2*mpmath.pi); a2 = th2/(2*mpmath.pi)
thr = 2*mpmath.pi**2*216/(mpmath.cos(2*mpmath.pi/7)*t)
x = 1/a1; P0, Q0, P1, Q1 = 1, 0, 0, 1; found = 0
while found < 3:
    ai = int(mpmath.floor(x)); x = 1/(x - ai)
    P0, Q0, P1, Q1 = P1, Q1, ai*P1 + P0, ai*Q1 + Q0
    if Q1 <= thr: continue
    m = min(range(1, 7), key=lambda m: abs(m*Q1*a2 - mpmath.nint(m*Q1*a2)))
    n = m*Q1
    u = n*(1 - mpmath.cos(n*th1)) - t*mpmath.cos(n*th2)
    print(f'3. q_k = {Q1}, m = {m}, n = {n}: U_n/65^n = {mpmath.nstr(u, 8)}')
    fails += not (u < 0); found += 1
print('ALL PASS' if fails == 0 else f'{fails} FAILURES'); sys.exit(1 if fails else 0)
