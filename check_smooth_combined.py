#!/usr/bin/env python3
"""Combine the prime-factor sieve of check_skolem_200000_smooth.py with the 17-adic
zero-free range of bound_checks.py.

Claim: if u(n) = 0 then n has a prime factor greater than CUTOFF = 1,921,062.

1. smooth_stage1.c lists, for every prime 11 <= p < CUTOFF (p != 13), the even residues
   s mod 2D with s = 228 mod gcd(2D,1008) and Re X^s + 2 Re Y^s = 0 mod p (the same
   first test as prime_branches in check_skolem_200000_smooth.py, in C for speed).
2. Each candidate goes through the unchanged auxiliary filters, exact-cancellation test and
   valuation lifting of check_skolem_200000_smooth.py (its definitions are loaded from that file).
3. 12 * prod(p^e over allowed p) < 10^24607, while bound_checks.py bound 20000 shows the
   least possible zero exceeds 10^24607. So a CUTOFF-smooth zero cannot exist.

Run: python3 check_smooth_combined.py            (sieve, about 3 min on 4 cores)
     python3 check_smooth_combined.py --full     (also reruns the 17-adic bound, about 18 min with gmpy2)
"""
import os, sys, subprocess, tempfile, math, hashlib
from math import gcd
if hasattr(sys, 'set_int_max_str_digits'): sys.set_int_max_str_digits(0)
HERE = os.path.dirname(os.path.abspath(__file__))
CUTOFF = 1_921_062
DIGITS = 24607

src = open(os.path.join(HERE, 'check_skolem_200000_smooth.py')).read()
ns = {}
exec(src.split('primes=[p for p')[0], ns)       # definitions only: crt, F, projection, special, V
crt, F, projection, special, V = (ns[k] for k in ('crt', 'F', 'projection', 'special', 'V'))

def stage1():
    tmp = tempfile.mkdtemp()
    exe = os.path.join(tmp, 'stage1')
    subprocess.run(['gcc', '-O2', '-o', exe, os.path.join(HERE, 'smooth_stage1.c')], check=True)
    cuts = [11, 1_000_000, 1_400_000, 1_700_000, CUTOFF + 1]
    procs = [subprocess.Popen([exe, str(a), str(b)], stdout=subprocess.PIPE, text=True)
             for a, b in zip(cuts, cuts[1:])]
    cand = {}
    for pr in procs:
        out, _ = pr.communicate(); assert pr.returncode == 0
        for line in out.split('\n'):
            if line:
                p, s = map(int, line.split()); cand.setdefault(p, []).append(s)
    return cand

def stage2(p, slist):
    P = 2*(p - (1 if p % 4 == 1 else -1))
    exps = set()
    for s in slist:
        r, L = crt(*crt(228, 1008, s, P), 0, p)
        if all(r % g in projection(q, g) for q, (T, S) in F.items() if (g := gcd(L, T))):
            if not special(p, r):
                Rp, Lp = r, L
                for a in range(1, 4):
                    v = V(Rp, p**(a + 1))
                    if v:
                        assert v % p**a == 0
                        exps.add(a); break
                    Rp, Lp = crt(Rp, Lp, 0, p**(a + 1))
                else:
                    raise AssertionError((p, r, L))
    assert len(exps) <= 1
    return exps.pop() if exps else None

if __name__ == '__main__':
    # sanity: the C sieve plus stage 2 reproduces the published 200,000 result
    cand = stage1()
    allowed = {p: e for p in sorted(cand) if (e := stage2(p, cand[p]))}
    small = {p: e for p, e in allowed.items() if p < 200_000}
    assert len(small) == 555 and len(str(12*math.prod(p**e for p, e in small.items()))) == 2656
    assert {p: e for p, e in allowed.items() if e > 1} == {331: 2}
    prod = 12*math.prod(p**e for p, e in allowed.items())
    print('allowed primes below', CUTOFF + 1, ':', len(allowed), '; 12*product has', len(str(prod)), 'digits')
    assert prod < 10**DIGITS
    if '--full' in sys.argv:
        sys.path.insert(0, HERE)
        import bound_checks
        k, n, D = bound_checks.bound(20000)
        assert n > 10**DIGITS
        print('17-adic: least possible zero has', len(str(n)), 'digits, sha256',
              hashlib.sha256(str(n).encode()).hexdigest())
    else:
        print('17-adic step not rerun; bound_checks.py bound 20000 gives no zero below 10^%d' % DIGITS)
    print('PASS: any zero index has a prime factor greater than', CUTOFF)
