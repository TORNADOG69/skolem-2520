"""Hard preset (SKOLEM tool "New Hard order-6", 76, 499, 4134, ...) under Baker's explicit abc conjecture.

u(n) = n + 2Re((4+i)X^n) + 68Re(Y^n), X = -4+7i, Y = 8+i.
PR #27's regrouping: for even n, u(n) = n + W + conj(W), W = v^n D, v = 3+2i, q = 2-i,
D = (4-i)conj(q)^n + 34 q^n.  At a zero, (a, b, c) = ((s/d)^2, (t/d)^2, |W|^2/d^2) with s = n/2,
t = |Im W|, d = gcd(s, t) is a coprime abc triple with c > 3364*65^n/n^2 and
rad(abc) < 400000*n*(5*sqrt 65)^n.

Sections:
 1. exact: first terms, the regrouping and the norm/size bounds for every even n <= 1000
 2. exact: the inequalities the triple inherits, at every even n <= 1000 (the general case is proved by hand in the note)
 3. Baker's conjecture c < (6/5) N (log N)^w / w! contradicts every zero with n >= 10^18,
    by a monotone analytic estimate checked here (uses theta(p_w) >= w(log w + loglog w - 1.076869))
 4. the same template for the survey's order-10 Positivity instance: the cutoff it gives
 5. sanity: theta(p_w) >= w log w for 19 <= w <= 200000 (direct)
python3 -I check_skolem_hard_preset_baker_abc.py   (standard library only, a few seconds)
"""
import math, time
t0 = time.time()

def gm(a, b): return (a[0]*b[0]-a[1]*b[1], a[0]*b[1]+a[1]*b[0])
def gp(a, n):
    r = (1, 0); b = a
    while n:
        if n & 1: r = gm(r, b)
        b = gm(b, b); n >>= 1
    return r
def cj(a): return (a[0], -a[1])
def add(a, b): return (a[0]+b[0], a[1]+b[1])
def sc(k, a): return (k*a[0], k*a[1])
def N(a): return a[0]*a[0]+a[1]*a[1]

X, Y = (-4, 7), (8, 1)
v, q = (3, 2), (2, -1)
assert gm(v, q) == Y and gm(v, cj(q)) == sc(-1, cj(X))

def u(n): return n + 2*gm((4, 1), gp(X, n))[0] + 68*gp(Y, n)[0]
assert [u(n) for n in range(6)] == [76, 499, 4134, 37393, 228720, 1799543]

# 1
for n in range(0, 1001, 2):
    D = add(gm((4, -1), gp(cj(q), n)), sc(34, gp(q, n)))
    W = gm(gp(v, n), D)
    assert u(n) == n + 2*W[0]
    assert 29**2 * 5**n < N(D) < 39**2 * 5**n
for n in range(1, 400, 2): assert u(n) % 2 == 1
print("1. regrouping u(n) = n + W + conj W, 29*5^(n/2) < |D| < 39*5^(n/2) (even n <= 1000), odd n gives odd u: ok")

# 2  (no zero occurs, so we check the inequalities the hypothetical triple would inherit)
for n in range(2, 1001, 2):
    D = add(gm((4, -1), gp(cj(q), n)), sc(34, gp(q, n)))
    W = gm(gp(v, n), D)
    s = n//2
    W2 = W[0]**2 + W[1]**2
    assert W2 == 13**n * N(D)                       # so c*d^2 = 13^n N(D): primes of c divide 13*N(D)
    assert W2 > 841 * 65**n and 4*W2 > 3364*65**n   # c = W2/d^2 >= W2/s^2 = 4*W2/n^2 > 3364*65^n/n^2
    assert W2 > s*s                                 # so Im W != 0 at a zero (t > 0)
    # rad(abc) <= s * t * 13 * N(D) with t <= |W|:  (13 s)^2 |W|^2 N(D)^2 < (400000 n)^2 25^n 65^n
    assert (13*s)**2 * W2 * N(D)**2 < (400000*n)**2 * 25**n * 65**n
print("2. inequalities for the hypothetical abc triple at every even n <= 1000: ok")

# 3
LOG = math.log
def kappa(L):
    l = LOG(L); ll = LOG(l)
    return (1 + ll)/(l - ll)
def check_tail(logc_coef, logc_const, logc_logn, logR_coef, logR_const, logR_logn, n0, kappa_coef=None):
    """Show logc(n) > log(6/5) + logR(n) + log((logR)^w/w!) for all n >= n0, where
    logc(n) >= logc_coef*n + logc_const - logc_logn*log n and logR(n) <= logR_coef*n + logR_const + logR_logn*log n."""
    n0 = float(n0)
    Lmax0 = logR_coef*n0 + logR_const + logR_logn*LOG(n0)
    Lk = Lmax0 if kappa_coef is None else kappa_coef*n0   # kappa is evaluated at a lower bound for log R
    k0 = kappa(Lk)
    assert 18*LOG(Lmax0) <= k0*Lk         # small-omega branch dominated (and stays so: L/log L grows)
    c1 = logc_coef - (1 + k0)*logR_coef
    assert c1 > 0
    g0 = c1*n0 + logc_const - logc_logn*LOG(n0) - LOG(1.2) - (1 + k0)*(logR_const + logR_logn*LOG(n0))
    assert g0 > 0
    assert c1 > (logc_logn + (1 + k0)*logR_logn)/n0     # derivative positive from n0 on
    return k0, c1, g0
# kappa decreasing for log L >= 40 (derivative check on a grid; analytic: numerator grows like loglog)
prev = 1e9
for l in [40 + 0.5*j for j in range(2000)]:
    k = (1 + LOG(l))/(l - LOG(l)); assert k < prev; prev = k
k0, c1, g0 = check_tail(LOG(65), LOG(3364), 2, LOG(5*math.sqrt(65)), LOG(400000), 1, 10**18)
print(f"3. Baker's explicit abc => no zero with n >= 10^18 (margin coefficient {c1:.4f} per unit n, kappa {k0:.4f}).")
print("   PR #12 excludes every zero below 10^434114 (10^4341328 with its 10^7 run), so under the conjecture the preset has no zero at all.")

# 4: positivity instance  u_n = w_n^2 - 2^n, w_n = 2 Re V, V = (2+3i)^n E, E = (1+2i)^n + 2(1-2i)^n.
#    u_n < 0 => |Re V| < 2^(n/2-1). Triple ((ReV/d)^2, (ImV/d)^2, |V|^2/d^2), x = 2 log d in [0, n log 2]:
#    log c >= n log 65 - x,  log R <= n log(5 sqrt 130) + log 351 - x  (rad c <= 13 N(E) <= 117*5^n).
#    F(L) = L + max_w log(L^w/w!) is increasing in L, and kappa is decreasing, so with L <= B - x and
#    B - x >= n log(5 sqrt 130 / 2) we may use k = kappa(n log(5 sqrt 130 / 2)). The condition
#    A - x > log 1.2 + (1+k)(B - x) is weakest at x = 0, which is what check_tail tests.
#    w_n != 0 for every n (w_n mod 7 never vanishes, checked below), so a = (Re V / d)^2 > 0.
for n in range(0, 200):
    E = add(gp((1, 2), n), sc(2, gp((1, -2), n)))
    V = gm(gp((2, 3), n), E)
    w = gp((-4, 7), n)[0] + gp((-4, -7), n)[0] + 2*gp((8, 1), n)[0] + 2*gp((8, -1), n)[0]
    assert w == 2*V[0]
    assert 5**n <= N(E) <= 9*5**n
# w_n mod 7 is periodic and never 0
st = {}; cur = [(1, 0)]*4; R4 = [(-4, 7), (-4, -7), (8, 1), (8, -1)]
while tuple(cur) not in st:
    st[tuple(cur)] = 1
    assert (cur[0][0] + cur[1][0] + 2*cur[2][0] + 2*cur[3][0]) % 7 != 0
    cur = [((c[0]*r[0]-c[1]*r[1]) % 7, (c[0]*r[1]+c[1]*r[0]) % 7) for c, r in zip(cur, R4)]
lo = None
for e in range(20, 300):
    try:
        check_tail(LOG(65), 0, 0, LOG(5*math.sqrt(130)), LOG(351), 0, 10.0**e,
                   kappa_coef=LOG(5*math.sqrt(130)/2))
        lo = e; break
    except AssertionError:
        pass
assert lo is not None
print(f"4. positivity instance: w_n = 2 Re V verified (n < 200); Baker's conjecture gives u_n > 0 for n >= 10^{lo},")
print(f"   but PR #22 checked only n < 10^11, so this does not settle it.")

# 5
def primes_upto(m):
    s = bytearray([1])*(m+1); s[0:2] = b'\x00\x00'
    for i in range(2, int(m**0.5)+1):
        if s[i]: s[i*i::i] = bytearray(len(s[i*i::i]))
    return [i for i in range(m+1) if s[i]]
P = primes_upto(3_000_000)
th = 0.0
for w, p in enumerate(P[:200000], 1):
    th += LOG(p)
    if w >= 19: assert th >= w*LOG(w)
print("5. theta(p_w) >= w log w for 19 <= w <= 200000: ok")
print(f"All checks passed in {time.time()-t0:.0f} s.")
