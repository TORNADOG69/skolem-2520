"""Checker for Example 4.5 of Lipton, Luca, Nieuwveld, Ouaknine, Purser, Worrell,
"On the Skolem Problem and the Skolem Conjecture" (LICS 2022).

    u(n+8) = 6u(n+7) - 25u(n+6) + 66u(n+5) - 120u(n+4) + 150u(n+3) - 89u(n+2) + 18u(n+1) - u(n)
    u(0..7) = 0, 0, -48, -120, 0, 520, 624, -2016

Claim (proved in Skolem-LICS22-Example-4.5-2026-12-14.md): u(n) = 0 exactly for n in {0, 1, 4},
over all integers n (the recurrence runs backwards over Z since the last coefficient is -1).
Standard library only. Run: python3 -I check_skolem_lics22_example45.py
"""
import cmath, math, random, time
T0 = time.time()
C = [6, -25, 66, -120, 150, -89, 18, -1]          # u(n+8) = sum C[i] u(n+7-i)
INIT = [0, 0, -48, -120, 0, 520, 624, -2016]
P = [1, -6, 25, -66, 120, -150, 89, -18, 1]       # x^8 - 6x^7 + ... + 1
K = 8

def polmul(a, b):
    r = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b): r[i + j] += x * y
    return r

def fwd(N):
    u = list(INIT)
    while len(u) < N: u.append(sum(C[i] * u[-1 - i] for i in range(K)))
    return u

def bwd(N):  # u(-1), u(-2), ..., u(-N)
    w = list(INIT); out = []
    for _ in range(N):
        num = w[7] - sum(C[i] * w[6 - i] for i in range(7))
        assert num % C[7] == 0
        val = num // C[7]; out.append(val); w = [val] + w[:7]
    return out

def u_mod(n, m):
    """u(n) mod m for n >= 0 by companion-matrix power."""
    M = [[0] * K for _ in range(K)]
    for i in range(K - 1): M[i][i + 1] = 1
    M[K - 1] = [C[K - 1 - j] % m for j in range(K)]
    def mul(A, B):
        return [[sum(A[i][k] * B[k][j] for k in range(K)) % m for j in range(K)] for i in range(K)]
    R = [[int(i == j) for j in range(K)] for i in range(K)]
    while n:
        if n & 1: R = mul(R, M)
        M = mul(M, M); n >>= 1
    return sum(R[0][j] * INIT[j] for j in range(K)) % m

def v(x, p):
    if x == 0: return math.inf
    k = 0
    while x % p == 0: x //= p; k += 1
    return k

def order(a, p):
    n = p - 1; o = n
    for q in set(factor(n)):
        while o % q == 0 and pow(a, o // q, p) == 1: o //= q
    return o

def factor(n):
    f = []; d = 2
    while d * d <= n:
        while n % d == 0: f.append(d); n //= d
        d += 1
    if n > 1: f.append(n)
    return f

# 1. Recurrence, factorization over Z, and the paper's closed form.
assert polmul([1, -4, 10, -12, 1], [1, -2, 7, -6, 1]) == P
rho = math.sqrt(2) + 1
lam1 = (1 + cmath.sqrt(1 - 4 * rho**2)) / 2; lam2 = (2 + cmath.sqrt(4 - 4 * rho**2)) / 2
r1 = (1 + cmath.sqrt(1 - 4 * rho**-2)) / 2; rt1 = (1 - cmath.sqrt(1 - 4 * rho**-2)) / 2
r2 = (2 + cmath.sqrt(4 - 4 * rho**-2)) / 2; rt2 = (2 - cmath.sqrt(4 - 4 * rho**-2)) / 2
u = fwd(40)
for n in range(16):
    cf = math.sqrt(2) * (lam1**n + lam1.conjugate()**n + 2 * lam2**n + 2 * lam2.conjugate()**n
                         - r1**n - rt1**n - 2 * r2**n - 2 * rt2**n)
    assert abs(cf - u[n]) < 1e-6 * max(1, abs(u[n])), (n, cf, u[n])
print("1. factorization (x^4-4x^3+10x^2-12x+1)(x^4-2x^3+7x^2-6x+1); closed form matches u(0..15): ok")

def certify(p):
    roots = [r for r in range(p) if sum(c * pow(r, 8 - i, p) for i, c in enumerate(P)) % p == 0]
    assert len(roots) == 8, (p, roots)            # 8 distinct roots in F_p, so all roots lie in Z_p
    L = 1
    for r in roots: L = L * order(r, p) // math.gcd(L, order(r, p))
    w = [x % p for x in INIT]; Z = []
    for n in range(L):
        if w[0] == 0: Z.append(n)
        w = w[1:] + [sum(C[i] * w[7 - i] for i in range(K)) % p]
    assert w == [x % p for x in INIT]              # period really is L
    vals = [v(u_mod(r + L, p**3), p) for r in (0, 1, 4)]
    return roots, L, Z, vals

# 2-3. The certificate at p = 4001.
p = 4001
roots, L, Z, vals = certify(p)
assert L == 2000 and Z == [0, 1, 4] and vals == [1, 1, 1], (L, Z, vals)
print(f"2. mod {p}: 8 distinct roots {roots}, period {L}, zero classes exactly {Z}: ok")
print(f"3. v_{p}(u(r+{L})) = {vals} for r = 0, 1, 4: ok")

# 4. Predicted valuations v(u(r + L t)) = 1 + v(t) on random t (the proof says the bracket is a unit times p).
random.seed(45)
for _ in range(40):
    t = random.randrange(1, 10**12) * (p ** random.randrange(0, 3))
    for r in (0, 1, 4):
        n = r + L * t
        vv = v(u_mod(n, p**6), p)
        assert vv == 1 + v(t, p), (r, t, vv)
print("4. v(u(r + 2000t)) = 1 + v(t) for 40 random t, r = 0, 1, 4: ok")

# 5. Independent certificates at two more primes.
for q in (4657, 4993):
    _, Lq, Zq, vq = certify(q)
    assert Zq == [0, 1, 4] and vq == [1, 1, 1]
    print(f"5. mod {q}: period {Lq}, zero classes {Zq}, valuations {vq}: ok")

# 6. Exact integers: no other zero for -3000 <= n < 3000.
uf = fwd(3000); ub = bwd(3000)
assert [n for n, x in enumerate(uf) if x == 0] == [0, 1, 4]
assert all(x != 0 for x in ub)
print("6. exact: zeros with -3000 <= n < 3000 are exactly 0, 1, 4: ok")
print(f"All checks passed. ({time.time() - T0:.0f} s)")
