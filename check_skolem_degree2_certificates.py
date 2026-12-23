#!/usr/bin/env python3
"""Degree-2 (and 3) polynomial parts restore congruence certificates.

Sequences  u(n) = P(n) + 2Re(c1 z1^n) + 2Re(c2 z2^n),  z1 = -19+4i, z2 = -16+11i
(the N = 377 root pair of PR #24, section 12).  Theorem G (PR #35) says: if P(n) = d + a n
then u is equidistributed mod every m coprime to a, so congruences can only use primes
dividing a.  This checker shows that with deg P >= 2 congruence certificates exist,
and it checks each certificate in a way independent of how it was found:

  * the SEARCH (part A) works in Z[i]/m with Gaussian powers and, at split primes q,
    with the value set of P mod q (branch test);
  * the VERIFIER (part B) never uses Z[i]: it rebuilds u(n) mod m from the integer
    order-(deg P + 5) linear recurrence (characteristic polynomial
    (x-1)^(deg P+1) (x^2+38x+377)(x^2+32x+377)), checks the period, lists the full zero
    set mod each modulus over a whole period, and then checks by CRT that no residue
    n mod L survives every condition.

Part C: 40 random quadratic, 40 random cubic, 40 random linear sequences, 40 forced-zero
controls (a real zero planted at n0 in 1..6).  Expected: every quadratic and cubic case
with no zero in 0..60 certified (cases with a real small zero are skipped and must not certify), no forced-zero control certified, linear certificates only via primes dividing a.
Runtime: a few minutes.  Pure Python 3, no packages.
"""
import math, random, sys

Z1, Z2 = (-19, 4), (-16, 11)

# ---------------- part A: search (Gaussian arithmetic) ----------------
def gmul(a, b, m): return ((a[0]*b[0]-a[1]*b[1]) % m, (a[0]*b[1]+a[1]*b[0]) % m)
def gpow(a, n, m):
    r = (1 % m, 0); a = (a[0] % m, a[1] % m)
    while n:
        if n & 1: r = gmul(r, a, m)
        a = gmul(a, a, m); n >>= 1
    return r
def isprime(x): return x > 1 and all(x % d for d in range(2, int(x**.5)+1))
def Pval(P, n, m): return sum(c*pow(n, k, m) for k, c in enumerate(P)) % m
def gorder(z, m):
    k, w = 1, gpow(z, 1, m)
    while w != (1 % m, 0): w = gmul(w, z, m); k += 1
    return k
def search(P, c1, c2, qmax=1500, Lcap=10**9):
    conds = []
    for p, k in ((2, 5), (3, 2), (5, 3)):
        m = p**k; L = math.lcm(gorder(Z1, m), gorder(Z2, m), m)
        ok = {n for n in range(L)
              if (Pval(P, n, m) + 2*gmul(c1, gpow(Z1, n, m), m)[0] + 2*gmul(c2, gpow(Z2, n, m), m)[0]) % m == 0}
        conds.append((m, L, ok))
    for q in range(17, qmax, 4):
        if q in (13, 29) or not isprime(q): continue
        T = math.lcm(gorder(Z1, q), gorder(Z2, q))
        x = T
        for p in (2, 3, 5, 7):
            while x % p == 0: x //= p
        if x != 1: continue
        V = {Pval(P, s, q) for s in range(q)}
        ok = set(); w1 = w2 = (1, 0)
        for r in range(T):
            e = (2*gmul(c1, w1, q)[0] + 2*gmul(c2, w2, q)[0]) % q
            if (-e) % q in V: ok.add(r)
            w1 = gmul(w1, Z1, q); w2 = gmul(w2, Z2, q)
        conds.append((q, T, ok))
    L, S, used = 1, {0}, []
    for m, T, ok in sorted(conds, key=lambda c: len(c[2])/c[1]):
        if len(ok) == T: continue
        L2 = math.lcm(L, T)
        if L2 > Lcap: continue
        S = {s + j*L for s in S for j in range(L2//L) if (s + j*L) % T in ok}
        L = L2; used.append(m)
        if not S: return sorted(used)
        if len(S) > 3*10**6: return None
    return None

# ---------------- part B: independent verifier (integer recurrence only) ----------------
def polymul(a, b):
    r = [0]*(len(a)+len(b)-1)
    for i, x in enumerate(a):
        for j, y in enumerate(b): r[i+j] += x*y
    return r
def exact_terms(P, c1, c2, N):
    """exact integers u(0..N-1) straight from the definition (big-int Gaussian powers)"""
    out = []; w1 = w2 = (1, 0)
    for n in range(N):
        out.append(sum(c*n**k for k, c in enumerate(P))
                   + 2*(c1[0]*w1[0]-c1[1]*w1[1]) + 2*(c2[0]*w2[0]-c2[1]*w2[1]))
        w1 = (w1[0]*Z1[0]-w1[1]*Z1[1], w1[0]*Z1[1]+w1[1]*Z1[0])
        w2 = (w2[0]*Z2[0]-w2[1]*Z2[1], w2[0]*Z2[1]+w2[1]*Z2[0])
    return out
def recurrence(P):
    cp = [1]
    for _ in range(len(P)): cp = polymul(cp, [-1, 1])        # (x-1)^(degP+1), low->high
    cp = polymul(cp, [377, 38, 1]); cp = polymul(cp, [377, 32, 1])
    k = len(cp) - 1
    return k, [-cp[i] for i in range(k)]                      # u(n+k) = sum coef[i] u(n+i)
def verify(P, c1, c2, mods):
    k, coef = recurrence(P)
    init = exact_terms(P, c1, c2, k + 40)
    for n in range(k, k + 40):                                # recurrence reproduces definition
        assert init[n] == sum(coef[i]*init[n-k+i] for i in range(k))
    zero_sets = []
    for m in mods:
        st = [x % m for x in init[:k]]; start = tuple(st); seq = []; n = 0
        while True:
            seq.append(st[0]); nxt = sum(coef[i]*st[i] for i in range(k)) % m
            st = st[1:] + [nxt]; n += 1
            if tuple(st) == start: break
            assert n < 10**7
        per = n
        zero_sets.append((m, per, {i for i, v in enumerate(seq) if v == 0}))
    # CRT: residues n mod L where every modulus still allows a zero.  For a split prime q the
    # period is T*q with gcd(T,q)=1, and n mod q is free, so project the zero set to n mod T.
    L, S = 1, {0}
    for m, per, Zs in zero_sets:
        if isprime(m) and m > 7 and per % m == 0:
            T = per // m
            assert math.gcd(T, m) == 1
            proj, mod = {z % T for z in Zs}, T
        else:
            proj, mod = Zs, per
        L2 = math.lcm(L, mod)
        S = {s + j*L for s in S for j in range(L2//L) if (s + j*L) % mod in proj}
        L = L2
    return len(S) == 0, L

def run_case(P, c1, c2, label=''):
    mods = search(P, c1, c2)
    if mods is None: return False, None
    ok, L = verify(P, c1, c2, mods)
    assert ok, ('search found a certificate the verifier rejects', P, c1, c2, mods)
    return True, (mods, L)

if __name__ == '__main__':
    fails = 0
    print('Showcase: u(n) = n^2 + n + 2Re(z1^n) + 2Re(z2^n)')
    ok, info = run_case([0, 1, 1], (1, 0), (1, 0)); print('  certified:', ok, info); fails += not ok
    print('  first terms', exact_terms([0, 1, 1], (1, 0), (1, 0), 8))
    print('Showcase: u(n) = 2n^2 + n + 2Re(z1^n)  (order 5)')
    ok, info = run_case([0, 1, 2], (1, 0), (0, 0)); print('  certified:', ok, info); fails += not ok
    print('Showcase: u(n) = n^3 + n + 2Re(z1^n) + 2Re(z2^n)')
    ok, info = run_case([0, 1, 0, 1], (1, 0), (1, 0)); print('  certified:', ok, info); fails += not ok
    random.seed(20261223)
    R = lambda: random.randint(-50, 50)
    tally = {'quad': 0, 'cubic': 0, 'lin': 0, 'lin_bad_prime': 0, 'forced_zero_certified': 0,
             'skipped_real_zero': 0, 'real_zero_certified': 0}
    def has_small_zero(P, c1, c2): return 0 in exact_terms(P, c1, c2, 61)
    nonlin = 0
    N = int(sys.argv[1]) if len(sys.argv) > 1 else 40
    for t in range(N):
        c1 = (R(), R()); c2 = (R(), R()); a = R(); d = R()
        b = random.choice([x for x in range(-30, 31) if x])
        for key, P in (('quad', [d, a, b]), ('cubic', [d, a, R(), random.choice([1, 2, 3, -1, 5])])):
            if has_small_zero(P, c1, c2):
                tally['skipped_real_zero'] += 1
                if search(P, c1, c2) is not None: tally['real_zero_certified'] += 1
                continue
            nonlin += 1
            tally[key] += run_case(P, c1, c2)[0]
        okl, info = (False, None) if has_small_zero([d, a], c1, c2) else run_case([d, a], c1, c2)
        if okl:
            tally['lin'] += 1
            # Theorem G: every certificate must use a modulus sharing a prime with a
            if not any(math.gcd(m, a) > 1 for m in info[0]): tally['lin_bad_prime'] += 1
        n0 = random.randint(1, 6)
        base = exact_terms([0, a, b], c1, c2, n0+1)[n0]
        P0 = [-base, a, b]
        assert exact_terms(P0, c1, c2, n0+1)[n0] == 0
        if search(P0, c1, c2) is not None: tally['forced_zero_certified'] += 1
    print(f'Random ({N} each):', tally)
    # Theorem 13.3: exact mod-32 criterion for n^2 + 2Re(c1 z1^n) + 2Re(c2 z2^n), z_j = 1 + 4 g_j
    rng = random.Random(5); mism = 0
    for _ in range(6000):
        g1 = (rng.randint(-30, 30), rng.randint(-30, 30)); g2 = (rng.randint(-30, 30), rng.randint(-30, 30))
        z1 = (1 + 4*g1[0], 4*g1[1]); z2 = (1 + 4*g2[0], 4*g2[1])
        c1 = (rng.randint(-40, 40), rng.randint(-40, 40)); c2 = (rng.randint(-40, 40), rng.randint(-40, 40))
        s_ = c1[0] + c2[0]; t_ = c1[0]*g1[0] - c1[1]*g1[1] + c2[0]*g2[0] - c2[1]*g2[1]
        safe = s_ % 16 not in (0, 8, (14 + 8*t_) % 16)
        w1 = w2 = (1, 0); hit = False
        for n in range(64):                       # z^n mod 32 has period | 8, n^2 mod 32 period 16
            if (n*n + 2*gmul(c1, w1, 32)[0] + 2*gmul(c2, w2, 32)[0]) % 32 == 0: hit = True; break
            w1 = gmul(w1, z1, 32); w2 = gmul(w2, z2, 32)
        mism += (safe == hit)
    print('Theorem 13.3 mod-32 criterion exact on 6000 random tuples: mismatches =', mism)
    fails += mism != 0
    fails += (tally['quad'] + tally['cubic'] != nonlin) + (tally['real_zero_certified'] != 0) + (tally['lin_bad_prime'] != 0) + (tally['forced_zero_certified'] != 0)
    print('ALL PASS' if fails == 0 else f'{fails} FAILURES')
    sys.exit(1 if fails else 0)
