#!/usr/bin/env python3
"""Checker for Skolem-LICS22-Example-3.5-2026-12-13.md.
Sequence (Lipton, Luca, Nieuwveld, Ouaknine, Purser, Worrell, LICS 2022, Example 3.5):
  u(n+6) = 6u(n+5) - 26u(n+4) + 66u(n+3) - 130u(n+2) + 150u(n+1) - 125u(n),
  u(0..5) = 0, 3, 11, -12, -125, -177.
Claim: u(n) = 0 only for n = 0 (over all integers n).
Standard library only. Run: python3 -I check_skolem_lics22_example35.py"""
import time, random
from fractions import Fraction as Fr
T0=time.time()
U0=[0,3,11,-12,-125,-177]; C=[6,-26,66,-130,150,-125]
P=[1,-6,26,-66,130,-150,125]   # x^6 - 6x^5 + 26x^4 - 66x^3 + 130x^2 - 150x + 125

def polmul(a,b):
    r=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b): r[i+j]+=x*y
    return r
# 1. Factorization and self-reciprocity.
assert polmul(polmul([1,-2,5],[1,-3,5]),[1,-1,5])==P
# roots of x^2 - b x + 5 have product 5, so the root set is closed under x -> 5/x
print("1. char poly = (x^2-2x+5)(x^2-3x+5)(x^2-x+5): roots 1+-2i, (3+-sqrt(-11))/2, (1+-sqrt(-19))/2, all of modulus sqrt 5, closed under x -> 5/x. ok")

# 2. Symmetry 5^n u(-n) = u(n) for all integers n.
# w(n) = 5^n u(-n) satisfies the same recurrence because P is self-reciprocal: x^6 P(5/x) = 125 P(x) (checked below),
# so it is enough that w and u agree at n = 0..5.
recip=[P[6-k]*5**k for k in range(7)]   # descending coefficients of x^6 P(5/x)
assert all(r==125*p for r,p in zip(recip,P))
seq={i:Fr(U0[i]) for i in range(6)}
for n in range(-1,-7,-1):
    seq[n]=(seq[n+6]-6*seq[n+5]+26*seq[n+4]-66*seq[n+3]+130*seq[n+2]-150*seq[n+1])/(-125)
assert all(5**n*seq[-n]==seq[n] for n in range(6))
print("2. x^6 P(5/x) = 125 P(x), and 5^n u(-n) = u(n) for n = 0..5, hence for all integers n. ok")

# 3. Mod 229: the six roots are distinct in F_229, u has period 228, and u(n) = 0 mod 229 only for n = 0 mod 228.
p=229
roots=[x for x in range(p) if sum(c*pow(x,6-k,p) for k,c in enumerate(P))%p==0]
assert len(roots)==6
disc_primes={2,5,11,19}   # disc(P) = -2^8 5^6 11 19; six distinct roots mod 229 already shows 229 does not divide it
assert p not in disc_primes
u=[x%p for x in U0]
while len(u)<228+6: u.append(sum(c*x for c,x in zip(C,u[-1:-7:-1]))%p)
assert u[228:234]==u[0:6]
Z=[n for n in range(228) if u[n]==0]
assert Z==[0]
print("3. mod 229: six distinct roots in F_229, period 228, the only zero class mod 228 is 0. ok")

# 4. p-adic step. For n = 228 t, f(t) = u(228 t) = sum_k c_k mu_k^t with mu_k = lambda_k^228 = 1 mod 229, c_k in Z_229
# (229 does not divide the discriminant). So f(t) = sum_m a_m t^m with v(a_m) >= m - (m-1)/228, i.e. v(a_m) >= 3 for m >= 3.
# a_0 = u(0) = 0. a_1 = 0: by step 2, f(t) = 5^(228 t) f(-t) for all integers t, both sides are 229-adic analytic
# (5^228 = 1 mod 229), so the identity holds as power series; comparing t-coefficients gives a_1 = -a_1.
assert pow(5,228,p)==1
# v(a_2) = 2: from f(1) = a_2 + sum_{m>=3} a_m and v(f(1)) = 2.
def u_at(n,M):
    A=[[0]*6 for _ in range(6)]
    for i in range(5): A[i][i+1]=1
    A[5]=[C[5-j] for j in range(6)]
    def mul(X,Y): return [[sum(X[i][k]*Y[k][j] for k in range(6))%M for j in range(6)] for i in range(6)]
    R=[[int(i==j) for j in range(6)] for i in range(6)]; B=A
    while n:
        if n&1: R=mul(R,B)
        B=mul(B,B); n>>=1
    return sum(R[0][j]*U0[j] for j in range(6))%M
def v(a,cap):
    k=0
    while a%p==0 and k<cap: a//=p; k+=1
    return k
M=p**12
assert v(u_at(228,M),12)==2
print("4. 5^228 = 1 mod 229 and v_229(u(228)) = 2, so a_0 = a_1 = 0, v(a_2) = 2, v(a_m) >= 3 for m >= 3: f(t) = t^2 (a_2 + ...), zero only at t = 0. ok")

# 5. Consequence check: v_229(u(228 t)) = 2 + 2 v_229(t) for random t (this is what step 4 predicts).
random.seed(1); tests=0
for _ in range(60):
    k=random.randrange(0,4); t=p**k*random.choice([x for x in range(1,10**6) if x%p])
    assert v(u_at(228*t,M),12)==2+2*k; tests+=1
print(f"5. v_229(u(228 t)) = 2 + 2 v_229(t) on {tests} random t up to about 10^16. ok")

# 6. Exact zeros: none for 1 <= n < 2000 (exact integers).
u=U0[:]
while len(u)<2000: u.append(sum(c*x for c,x in zip(C,u[-1:-7:-1])))
assert [n for n in range(2000) if u[n]==0]==[0]
print("6. exact: the only zero with 0 <= n < 2000 is n = 0. ok")

# 7. Cross-check at other primes: every prime below 3000 (not 2, 5, 11, 19) where n = 0 mod L is the only zero class.
def single_class(q):
    w=[x%q for x in U0]; st=tuple(w); n=0; Zc=[0]
    while True:
        x=sum(c*y for c,y in zip(C,w[-1:-7:-1]))%q; w=w[1:]+[x]; n+=1
        if tuple(w)==st: break
        if w[0]==0: Zc.append(n)
        if n>200000: return None
    return n if Zc==[0] else None
good=[]
q=3
from math import isqrt
while q<3000:
    if all(q%d for d in range(2,isqrt(q)+1)) and q not in disc_primes:
        L=single_class(q)
        if L: good.append((q,L))
    q+=2
assert (229,228) in good
print(f"7. primes below 3000 where 0 is the only zero class: {good}. ok")
print(f"All checks passed. ({time.time()-T0:.0f} s)")
