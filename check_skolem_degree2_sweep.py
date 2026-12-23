#!/usr/bin/env python3
"""Independent verification of the degree-2 sweep (write-up section 13).

For every equal-norm root pair (z1, z2) below norm 3000 (3,360 pairs, file
degree2_sweep_n2_plus_n_norm3000.jsonl, one JSON row [N, z1, z2, moduli or null]),
u(n) = n^2 + n + 2Re(z1^n) + 2Re(z2^n).
 * rows with moduli: the certificate is re-checked using only the integer recurrence
   (char. poly (x-1)^3 (x^2 - 2Re z1 x + N)(x^2 - 2Re z2 x + N)), full periods, CRT;
 * rows with null: a real zero n < 80 must exist.
Usage: python3 -I check_skolem_degree2_sweep.py [first] [last]   (default all; about 10-20 min)
"""
import json, math, sys

def isprime(x): return x > 1 and all(x % d for d in range(2, int(x**.5)+1))
def polymul(a, b):
    r = [0]*(len(a)+len(b)-1)
    for i, x in enumerate(a):
        for j, y in enumerate(b): r[i+j] += x*y
    return r
def terms(z1, z2, K):
    out = []; w1 = w2 = (1, 0)
    for n in range(K):
        out.append(n*n + n + 2*w1[0] + 2*w2[0])
        w1 = (w1[0]*z1[0]-w1[1]*z1[1], w1[0]*z1[1]+w1[1]*z1[0])
        w2 = (w2[0]*z2[0]-w2[1]*z2[1], w2[0]*z2[1]+w2[1]*z2[0])
    return out
def verify(N, z1, z2, mods):
    cp = polymul(polymul(polymul([-1, 1], [-1, 1]), [-1, 1]), [N, -2*z1[0], 1])
    cp = polymul(cp, [N, -2*z2[0], 1]); k = 7; coef = [-cp[i] for i in range(k)]
    init = terms(z1, z2, k + 30)
    for n in range(k, k + 30): assert init[n] == sum(coef[i]*init[n-k+i] for i in range(k))
    L, S = 1, {0}
    for m in mods:
        assert math.gcd(m, N) == 1
        st = [x % m for x in init[:k]]; start = tuple(st); seq = []; n = 0
        while True:
            seq.append(st[0]); st = st[1:] + [sum(coef[i]*st[i] for i in range(k)) % m]; n += 1
            if tuple(st) == start: break
            assert n < 5*10**6
        Zs = {i for i, v in enumerate(seq) if v == 0}
        if isprime(m) and m > 7 and n % m == 0 and math.gcd(n//m, m) == 1:
            T = n // m; proj, mod = {z % T for z in Zs}, T
        else:
            proj, mod = Zs, n
        L2 = math.lcm(L, mod)
        S = {s + j*L for s in S for j in range(L2//L) if (s + j*L) % mod in proj}
        L = L2
        if not S: return True
    return False

rows = [json.loads(l) for l in open('degree2_sweep_n2_plus_n_norm3000.jsonl')]
lo = int(sys.argv[1]) if len(sys.argv) > 1 else 0
hi = int(sys.argv[2]) if len(sys.argv) > 2 else len(rows)
cert = zero = bad = 0
for N, z1, z2, mods in rows[lo:hi]:
    if mods:
        ok = verify(N, z1, z2, mods); cert += ok; bad += not ok
    else:
        if 0 in terms(z1, z2, 80): zero += 1
        else: bad += 1; print('uncertified, no small zero:', N, z1, z2)
print(f'rows {lo}..{hi}: certified and re-verified {cert}, real small zero {zero}, problems {bad}')
print('ALL PASS' if bad == 0 else 'FAIL'); sys.exit(1 if bad else 0)
