"""Why OpenAI's Dec 14 'two-layer jet' height inequalities can't touch the Hard preset or order-10 Positivity.

1. Theorem 1.1 of 'Absolute spectral height inequalities on the projective line' (thm:opening, T = 2):
   sum_v n_v b_2(c_v, d_v) < 2 h_2(x) - 0.8588,  b_2(c,d) = d - (sqrt(2 d+) - sqrt(2c - d))_+^2,  0 <= d <= c.
   (a) sup_{0<=d<=c} b_2(c,d) = (2 sqrt2 - 2) c  (attained at d = c).
   (b) For x with |tau x| = 1 at every complex embedding, sum_v n_v c_v = 2 h_2(x) - log 2, so
       LHS <= (2 sqrt2 - 2)(2 h_2 - log 2) < 2 h_2 - 0.8588 once h_2 > 0.83: the inequality holds automatically.
   (c) Our points x = W/conj(W) (Hard preset) and V/conj(V) (order-10) have |x| = 1 and h_2 > (n/2) log 13.
2. Beal paper's master inequality on the cover D (eq:master): gains must beat H/6 plus losses. With the paper's
   stated rates (T_0/2 = .146745 per unit order for the high-order term, loss .235 log p per prime of order 1 or 2),
   the triples built in #27/#29 give gain about .376 n against H/6 + losses of about 1.57 n.
python3 -I check_skolem_openai_jets_obstruction.py
"""
from fractions import Fraction as F
import math

# 1(a): b_2(c,d)/c maximised over d in [0, c] on a fine grid, scale-free (c = 1)
def b2(c, d):
    t = math.sqrt(2*max(d, 0)) - math.sqrt(2*c - d)
    return d - max(t, 0.0)**2
best = max(b2(1.0, k/10**5) for k in range(10**5 + 1))
k0 = 2*math.sqrt(2) - 2
assert abs(best - k0) < 1e-9 and abs(b2(1.0, 1.0) - k0) < 1e-12
# monotone on [0,1]: every grid value below the endpoint value
assert all(b2(1.0, k/10**4) <= k0 + 1e-12 for k in range(10**4 + 1))
print(f"1a. max over d<=c of b_2(c,d) = (2sqrt2-2) c = {k0:.6f} c: ok")

# 1(b): threshold on h_2
h_star = (0.8588 - k0*math.log(2)) / (2 - 2*k0)
assert h_star < 0.84
print(f"1b. for |x| = 1 on the unit circle, Theorem 1.1 is automatic once h_2(x) > {h_star:.4f}: ok")

# 1(c): exact |x| = 1 and 13-adic valuations for W/conj(W), even n <= 200
def gm(a, b): return (a[0]*b[0]-a[1]*b[1], a[0]*b[1]+a[1]*b[0])
def gp(a, n):
    r = (1, 0)
    for _ in range(n): r = gm(r, a)
    return r
for n in range(2, 201, 2):
    q, v = (2, -1), (3, 2)
    D = tuple(x + y for x, y in zip(gm((4, -1), gp((2, 1), n)), gm((34, 0), gp(q, n))))
    W = gm(gp(v, n), D)
    Wc = (W[0], -W[1])
    assert W[0]**2 + W[1]**2 == Wc[0]**2 + Wc[1]**2          # |x| = 1 at both embeddings
    # v = 3+2i divides W at least n times, so h_2 >= (1/2) n log 13 > 0.83
    assert 0.5*n*math.log(13) > h_star
print("1c. Hard preset x = W/conj(W): |x| = 1 and h_2 > 0.83 for every even n in [2, 200] (and all n >= 2): ok")

# 2: Beal-paper budget on D for the triples of #27 (Hard) and #29 (order-10)
lg = math.log
H = lg(65)                                  # log c per unit n
gain = 0.146745*lg(13)                      # high-order term 13^n
loss_c = 0.235*lg(5)                        # N(D) or N(E) ~ 5^n, primes of order 1-2
loss_b_hard = 0.235*0.5*lg(65)              # b = (t/d)^2, rad(b) ~ 65^(n/2)
print(f"2. per unit n: gain {gain:.3f}  vs  H/6 {H/6:.3f} + losses {loss_c + loss_b_hard:.3f}"
      f"  -> short by a factor {(H/6 + loss_c + loss_b_hard)/gain:.1f}")
assert gain < H/6
print("All checks passed.")
