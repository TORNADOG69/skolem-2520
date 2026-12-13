#!/usr/bin/env python3
"""Checker for Skolem-Level-Anchors-2026-12-14.md (widens PR #20, Theorems 3 and 4).
Sequences u(n) = a*n + sum_j 2 Re(c_j z_j^n), c_j = A_j + B_j i, z_j Gaussian integers.
Theorem 6: split anchor with mixed quadratic characters (A-type and B-type terms).
Theorem 7: the same at every 2-power level t, with characters of order 2^(s-t+1).
Theorem 9: the exact level e* at which a past-frontier pair gets an A-type family (section 9).
Standard library only. Run: python3 -I check_skolem_level_anchors.py   (about 2 min)"""
import random, itertools, time
from math import gcd
T0=time.time()
def gmul(a,b,M=None):
    r=(a[0]*b[0]-a[1]*b[1], a[0]*b[1]+a[1]*b[0])
    return r if M is None else (r[0]%M, r[1]%M)
def gpow(a,n,M):
    r=(1%M,0); a=(a[0]%M,a[1]%M)
    while n:
        if n&1: r=gmul(r,a,M)
        a=gmul(a,a,M); n>>=1
    return r
def norm(z): return z[0]**2+z[1]**2
def conj(z): return (z[0],-z[1])
def u_mod(n,t,a,M):
    s=a*n
    for c,z in t: s+=2*gmul(c,gpow(z,n,M),M)[0]
    return s%M
def exact_u(n,t,a):
    s=a*n
    for c,z in t:
        w=(1,0)
        for _ in range(n): w=gmul(w,z)
        s+=2*(c[0]*w[0]-c[1]*w[1])
    return s
def v_p(x,p,cap):
    v=0
    while x%p==0 and v<cap: x//=p; v+=1
    return v
def isprime(n): return n>1 and all(n%d for d in range(2,int(n**.5)+1))
def sqrtm1(p): return [y for y in range(p) if y*y%p==p-1][0]
def split2(D):
    s=(D&-D).bit_length()-1; return s, D>>s

# ---------- 1. 2-power pinning at level t: a odd, every N(z_j) odd, sum A = 2^(t-2) mod 2^(t-1)
#            => u(n) = 0 mod 2^t only for n = 2^(t-1) mod 2^t.  Exhaustive for t = 2..4 (k = 1, 2), t = 5 (k = 1).
cnt=0
for t_ in (2,3,4,5):
    M=2**t_; Zs=[(x,y) for x in range(M) for y in range(M) if (x*x+y*y)%2]
    Cs=list(itertools.product(range(max(1,M//2)),repeat=2))
    for k in ((1,2) if t_<5 else (1,)):
        zl=Zs if (k==1 or t_<4) else random.Random(t_).sample(Zs,24)
        for zs in itertools.product(zl,repeat=k):
            pw=[[gpow(z,n,M) for n in range(M)] for z in zs]
            for cs in itertools.product(Cs,repeat=k):
                if sum(c[0] for c in cs)%(M//2)!=(2**(t_-2))%(M//2): continue
                for n in range(M):
                    base=sum(2*(c[0]*w[n][0]-c[1]*w[n][1]) for c,w in zip(cs,pw))
                    for a in (1,3):
                        if (a*n+base)%M==0: assert n%M==M//2
                        cnt+=1
print(f"1. level-t pinning: zeros mod 2^t only at n = 2^(t-1) mod 2^t, t = 2..5 ({cnt} cases; t = 4, k = 2 on a sample of z). ok")

# ---------- 2. Teichmuller character at level t (split p): omega(x)^(m 2^(t-1) k) is the Teichmuller lift of psi(x)^k,
#            psi(x) = x^((p-1)/2^e) mod p (e = s-t+1), for every odd k.  Checked mod p^10 for every x mod p.
K=10; cc=0
for p in (13,17,41,73,89,97,113,193,257):
    D=p-1; s,m=split2(D); M=p**K
    for x in range(1,p):
        w=pow(x,p**K,M)                       # Teichmuller lift of x mod p^K
        for t_ in range(2,s+1):
            e=s-t_+1; ps=pow(x,(p-1)>>e,p)
            for k in range(1,2**e,2):
                assert pow(w,m*2**(t_-1)*k,M)==pow(pow(ps,k,p),p**K,M); cc+=1
print(f"2. omega(x)^(m 2^(t-1) k) = Teichmuller(psi(x)^k) mod p^10 ({cc} cases, p up to 257). ok")

# ---------- 3. Anchor sum S(r) mod p^12 (split), via Teichmuller lifts.
def S_split(t,p,r):
    K=12; M=p**K; I=sqrtm1(p)
    for _ in range(K+2): I=(I-(I*I+1)*pow(2*I,-1,M))%M
    s=0
    for c,z in t:
        for cc_,zz in ((c,z),(conj(c),conj(z))):
            val=(zz[0]+zz[1]*I)%M; w=pow(pow(val,p**(K+1),M),r,M)
            s=(s+(cc_[0]+cc_[1]*I)*w)%M
    return s
def psi_split(z,p,e,I):
    """psi(phi z) = (z mod p)^((p-1)/2^e) as an exponent of I in mu_4 (0: 1, 1: I, 2: -1, 3: -I), or None if not in mu_4."""
    x=pow((z[0]+z[1]*I)%p,(p-1)>>e,p)
    return {1:0,I:1,p-1:2,p-I:3}.get(x)

def member7(p,t_,k,R,rng):
    """Random member of Corollary 7b at split p, level t, k terms. Each term has psi(z), psi(zbar) in mu_4 with
    psi(zbar) = +-psi(z); its group is (A or B type, real or imaginary psi); each group's signed sum must vanish."""
    D=p-1; s,m=split2(D); e=s-t_+1; I=sqrtm1(p)
    zs=[];grp=[];sg=[]; tries=0
    while len(zs)<k:
        tries+=1
        if tries>20000: return None
        z=(rng.randint(-R,R),rng.randint(-R,R)); N=norm(z)
        if N<2 or N%2==0 or N%p==0: continue
        a1,a2=psi_split(z,p,e,I),psi_split(conj(z),p,e,I)
        if a1 is None or a2 is None or (a1-a2)%2: continue
        ty='A' if a1==a2 else 'B'; im=a1%2
        zs.append(z); grp.append((ty,im)); sg.append(1 if a1 in (0,1) else -1)
    for _ in range(400):
        A=[rng.randint(-10**5,10**5) for _ in range(k)]; B=[rng.randint(-10**5,10**5) for _ in range(k)]
        for g in set(grp):
            idx=[j for j in range(k) if grp[j]==g]; j0=idx[-1]; X=A if g[0]=='A' else B
            X[j0]=-sg[j0]*sum(sg[j]*X[j] for j in idx if j!=j0)
        if sum(A)%2**(t_-1)==(2**(t_-2))%2**(t_-1): break
    else: return None
    A=[m*x for x in A]; B=[m*x for x in B]
    a=rng.choice([x for x in range(-199,200) if x%2 and gcd(x,p*m)==1])
    return [((A[j],B[j]),zs[j]) for j in range(k)],a,D,s,m,grp

rng=random.Random(14); tests=vals=0; seen=set()
for p in (13,17,29,37,41,73,89,97,113,193,241,257):
    D=p-1; s,m=split2(D)
    for t_ in range(2,s+1):
        for k in (2,3):
            got=0
            for _ in range(40):
                if got>=3: break
                res=member7(p,t_,k,25,rng)
                if res is None: continue
                t,a,D,s,m,grp=res; got+=1; seen.add((p,t_,' '.join(sorted(g[0]+('i' if g[1] else 'r') for g in grp))))
                cls=[m*2**(t_-1)*kk%D for kk in range(1,2**(s-t_+1),2)]
                for r in cls: assert S_split(t,p,r)==0
                for n in range(2*D):
                    if u_mod(n,t,a,D)==0: assert n%D in cls
                for n in range(30): assert exact_u(n,t,a)!=0
                for _ in range(3):
                    r=rng.choice(cls); sv=rng.randrange(0,3); mm=p**(sv+1); x=(p**sv*rng.randrange(1,p))%mm
                    n=r+D*(((x-r)*pow(D,-1,mm))%mm)+D*mm*rng.randrange(1,10**6)
                    assert v_p(u_mod(n,t,a,p**5),p,5)==v_p(n,p,5)==sv; vals+=1
                tests+=1
kinds=sorted({ty for _,_,ty in seen}); lv=sorted({(p,t_) for p,t_,_ in seen})
print(f"3. Theorem 7 (split): {tests} random members at p = 13..257, {len(lv)} (p, t) levels, k = 2, 3, {len(kinds)} mixes of term groups (A/B type, real/imaginary psi): S(r) = 0 mod p^12 at every allowed class, zeros mod D only there, no zero for n < 30, {vals} valuation tests. ok")

# ---------- 4. Explicit example (Corollary 7b, p = 17, t = 3, psi = +-i): A odd, any B1, B2:
#            n + 2Re((A + B1 i)(-18+i)^n) + 2Re((A + B2 i)(-17+6i)^n) != 0.
z1,z2=(-18,1),(-17,6); I=sqrtm1(17)
assert norm(z1)==norm(z2)==325
e=2   # s = 4, t = 3
pv=[psi_split(z,17,e,I) for z in (z1,conj(z1),z2,conj(z2))]
assert pv[0]==pv[1] and pv[2]==pv[3] and pv[0]%2==1 and (pv[0]-pv[2])%4==2   # both A-type, imaginary, opposite signs
rng=random.Random(5); ex=0
for _ in range(60):
    A=2*rng.randint(-10**6,10**6)+1; B1=rng.randint(-10**6,10**6); B2=rng.randint(-10**6,10**6)
    t=[((A,B1),z1),((A,B2),z2)]
    for r in (4,12): assert S_split(t,17,r)==0
    for n in range(32):
        if u_mod(n,t,1,16)==0: assert n%16 in (4,12)
    for n in range(40): assert exact_u(n,t,1)!=0
    ex+=1
# and the residue condition is exhaustive mod 16 over (A, B1, B2) mod 8
for A,B1,B2 in itertools.product(range(8),repeat=3):
    if A%2==0: continue
    t=[((A,B1),z1),((A,B2),z2)]
    for n in range(16):
        if u_mod(n,t,1,16)==0: assert n%16 in (4,12)
print(f"4. explicit Corollary 7b example (p = 17, t = 3) on the past-frontier pair (-18+i, -17+6i): psi values as claimed, {ex} random members with no zero for n < 40 and S(4) = S(12) = 0 mod 17^12; mod-16 pinning exhaustive. ok")

# ---------- 5. Inert version (Theorem 7'): q = 3 mod 4, D = q^2 - 1, psi = x^((q^2-1)/2^e) on F_{q^2}; psi(z)=+-1 forces psi(zbar)=psi(z).
for q in (3,7,11,19,23,31,43):
    D=q*q-1; s,m=split2(D)
    for x,y in itertools.product(range(q),repeat=2):
        if (x,y)==(0,0): continue
        for t_ in range(2,s+1):
            e=s-t_+1; a=gpow((x,y),D>>e,q)
            if a in ((1,0),(q-1,0)): assert gpow((x,q-y),D>>e,q)==a
print("5. inert character lemma: psi(z) = +-1 implies psi(zbar) = psi(z) in F_{q^2}, q = 3..43, all levels. ok")

# ---------- 6. Coverage over the 148 past-frontier equal-norm pairs of norm < 3000 (PR #20's list).
def assoc(z,w):
    for u in ((1,0),(0,1),(-1,0),(0,-1)):
        if gmul(z,u)==tuple(w): return True
    return False
def factor(n):
    f={};d=2
    while d*d<=n:
        while n%d==0: f[d]=f.get(d,0)+1; n//=d
        d+=1
    if n>1: f[n]=f.get(n,0)+1
    return f
def gval(z,pi):
    v=0; N=norm(pi)
    while True:
        a=z[0]*pi[0]+z[1]*pi[1]; b=z[1]*pi[0]-z[0]*pi[1]
        if a%N or b%N: return v
        z=(a//N,b//N); v+=1
def gprimes_dividing(n):
    out=[]
    for q in factor(n):
        if q==2: out.append((1,1))
        elif q%4==3: out.append((q,0))
        else:
            for x in range(1,q):
                y2=q-x*x
                if y2>0 and int(y2**.5)**2==y2:
                    y=int(y2**.5); out+=[(x,y),(x,-y)]; break
    return out
def past_frontier(z1,z2):
    roots=[z1,conj(z1),z2,conj(z2)]
    for i in range(4):
        for j in range(i+1,4):
            if assoc(roots[i],roots[j]): return False
    if norm(z1)!=norm(z2): return False
    for pi in gprimes_dividing(norm(z1)*norm(z2)):
        if sum(1 for r in roots if gval(r,pi)==0)<2: return False
    return True
def reps(N):
    out=[(x,y) for x in range(-int(N**.5)-1,int(N**.5)+2) for y in range(1,int(N**.5)+2) if x*x+y*y==N]
    keep=[]
    for z in out:
        if not any(assoc(z,k) or assoc(conj(z),k) for k in keep): keep.append(z)
    return keep
pairs=[(R[i],R[j]) for N in range(2,3000) for R in [reps(N)] for i in range(len(R)) for j in range(i+1,len(R)) if past_frontier(R[i],R[j])]
assert len(pairs)==148 and all(norm(a)%2 for a,b in pairs)
P=[p for p in range(5,3000) if p%4==1 and isprime(p)]
SQ={p:sqrtm1(p) for p in P}
firstA={}; levels={}
for pq in pairs:
    N=norm(pq[0]); V=set()
    for p in P:
        if N%p==0: continue
        D=p-1; s,m=split2(D); I=SQ[p]
        for t_ in range(2,s+1):
            e=s-t_+1
            ps=[psi_split(z,p,e,I) for z in pq]; pb=[psi_split(conj(z),p,e,I) for z in pq]
            if None in ps+pb or any((a-b)%2 for a,b in zip(ps,pb)): continue
            grp=[('A' if a==b else 'B', a%2) for a,b in zip(ps,pb)]
            sgn=[1 if a in (0,1) else -1 for a in ps]
            if grp[0][0]=='A' and grp[1][0]=='A':
                if grp[0]!=grp[1] or sgn[0]==sgn[1]: continue   # forces A1 = A2 = 0 or A1 + A2 = 0
                if t_==2: continue                              # A1 = A2 makes A1 + A2 even
            V.add(t_-2)
            if grp[0]==grp[1]==('A',0) and t_==s and pq not in firstA: firstA[pq]=p
    levels[pq]=min(set(range(20))-V)
big=[p for p in range(3001,30000,4) if isprime(p)]
for pq in pairs:
    if pq in firstA: continue
    N=norm(pq[0])
    for p in big:
        s,m=split2(p-1)
        if s<3 or N%p==0: continue
        I=sqrtm1(p); ps=[psi_split(z,p,1,I) for z in pq]; pb=[psi_split(conj(z),p,1,I) for z in pq]
        if ps[0]==pb[0] and ps[1]==pb[1] and ps[0]!=ps[1]: firstA[pq]=p; break
missA=[pq for pq in pairs if pq not in firstA]
# Obstruction for the rest: z1*z2 = (unit)(rational square)(Gaussian square), so (phi(z1) phi(z2) / p) = 1 at every p = 1 mod 8.
from math import isqrt
def gsq(z):
    for u in ((1,0),(0,1),(-1,0),(0,-1)):
        w=gmul(z,u); n=isqrt(isqrt(w[0]**2+w[1]**2))+1
        if any(gmul((x,y),(x,y))==w for x in range(-n,n+1) for y in range(-n,n+1)): return True
    return False
for z1,z2 in missA:
    z=gmul(z1,z2); g=gcd(*z); N=norm(z1)
    # the squarefree part of g is 1 or that of N; either way (g/p) = 1 whenever (N/p) = 1, and (unit/p) = 1 for p = 1 mod 8
    sqf=lambda n: [n//(d*d) for d in range(isqrt(n),0,-1) if n%(d*d)==0][0]
    assert sqf(g) in (1,sqf(N)) and gsq((z[0]//g,z[1]//g))
    ok7=False
    for p in P:
        if N%p==0: continue
        s,m=split2(p-1); I=SQ[p]
        for t_ in range(3,s):
            e=s-t_+1; ps=[psi_split(zz,p,e,I) for zz in (z1,z2)]; pb=[psi_split(conj(zz),p,e,I) for zz in (z1,z2)]
            if None in ps+pb: continue
            if ps==pb and ps[0]%2==1 and ps[1]%2==1 and ps[0]!=ps[1]: ok7=True; break
        if ok7: break
    assert ok7
from collections import Counter
lc=Counter(levels.values())
assert min(levels.values())>=6
print(f"6. {len(firstA)} of the 148 past-frontier pairs get a Theorem 6 A-type family (A1 = A2, B1 and B2 free) at a split prime p = 1 mod 8 (largest first prime {max(firstA.values())}); "
      f"for the other {len(missA)}, z1*z2 is a unit times a rational number whose squarefree part is 1 or that of N, times a Gaussian square, so no prime can give one (they still get Corollary 7b families); "
      f"with Theorem 7 at split primes below 3000, every pair has a family for each 2-adic valuation 0..5 of A1+A2 (first gap: {dict(sorted(lc.items()))}). ok")

# ---------- 7. Controls: the anchor needs the stated character values.
rng=random.Random(9); broke=tried=0
for _ in range(100):
    res=member7(17,3,2,25,rng)
    if res is None: continue
    tried+=1
    t,a,D,s,m,grp=res
    (A1,B1),z=t[0]; tt=[((A1+(1 if grp[0][0]=='A' else 0),B1+(1 if grp[0][0]=='B' else 0)),z),t[1]]
    if any(S_split(tt,17,r)!=0 for r in (4,12)): broke+=1
assert tried>=50 and broke==tried
print(f"7. controls: moving the constrained coefficient by one breaks the anchor ({broke} of {tried} members). ok")
# ---------- 8. Square norms (PR #20's open item; Theorem 3 never applies since (N/p) = 1 for every p).
def reps2(N):
    out=[]
    for x in range(-isqrt(N),isqrt(N)+1):
        y2=N-x*x
        if y2>0 and isqrt(y2)**2==y2: out.append((x,isqrt(y2)))
    keep=[]
    for z in out:
        if not any(assoc(z,k) or assoc(conj(z),k) for k in keep): keep.append(z)
    return keep
sqp=[(R[i],R[j]) for r in range(3,1500,2) for R in [reps2(r*r)] for i in range(len(R)) for j in range(i+1,len(R)) if past_frontier(R[i],R[j])]
P2=[p for p in range(5,5000) if p%4==1 and isprime(p)]; SQ2={p:sqrtm1(p) for p in P2}
fam={}
for pq in sqp:
    N=norm(pq[0])
    for p in P2:
        if N%p==0: continue
        s,m=split2(p-1); I=SQ2[p]
        for t_ in range(3,s+1):
            e=s-t_+1
            ps=[psi_split(z,p,e,I) for z in pq]; pb=[psi_split(conj(z),p,e,I) for z in pq]
            if None in ps+pb or ps!=pb: continue
            if ps[0]%2==ps[1]%2 and ps[0]!=ps[1]: fam[pq]=(p,t_); break
        if pq in fam: break
assert len(fam)==len(sqp)
# test members on the first few: A1 = A2 = m*A with the right 2-adic class, B free (both terms A-type, same group, opposite signs)
rng=random.Random(23); mt=0
for pq in sqp[:6]:
    p,t_=fam[pq]; s,m=split2(p-1); D=p-1
    for _ in range(4):
        while True:
            A=rng.randint(-10**5,10**5)
            if (2*m*A)%2**(t_-1)==(2**(t_-2))%2**(t_-1): break
        t=[((m*A,m*rng.randint(-10**5,10**5)),pq[0]),((m*A,m*rng.randint(-10**5,10**5)),pq[1])]
        cls=[m*2**(t_-1)*kk%D for kk in range(1,2**(s-t_+1),2)]
        for r in cls: assert S_split(t,p,r)==0
        for n in range(2*D):
            if u_mod(n,t,1,D)==0: assert n%D in cls
        for n in range(20): assert exact_u(n,t,1)!=0
        mt+=1
print(f"8. square norms: all {len(sqp)} past-frontier equal-norm pairs with odd square norm below 1500^2 (smallest {sqp[0]}, norm {norm(sqp[0][0])}) get an A-type family (A1 = A2, B1 and B2 free) at a level t >= 3 below p = 5000; {mt} random members on six of them pass the anchor, pinning and small-n tests. ok")

# ---------- 9. Theorem 9: exact level of the A-type family for every past-frontier pair.
def mr_prime(n):
    if n<2: return False
    for a in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n%a==0: return n==a
    d=n-1;s=0
    while d%2==0: d//=2;s+=1
    for a in (2,3,5,7,11,13,17,19,23,29,31,37):
        x=pow(a,d,n)
        if x in (1,n-1): continue
        for _ in range(s-1):
            x=x*x%n
            if x==n-1: break
        else: return False
    return True
def fast_sqrtm1(p):
    for g in range(2,p):
        if pow(g,(p-1)//2,p)==p-1: return pow(g,(p-1)//4,p)
def v2(n):
    return (n&-n).bit_length()-1
def agree_split(z1,z2):
    """For a past-frontier pair: split primes p | N where z1, z2 are divisible by the same Gaussian prime (agree)
    or by conjugate ones (disagree), with v_p(N). Asserts the structure the proof uses."""
    N=norm(z1); ag=[]; dis=[]
    for q,v in factor(N).items():
        assert q%4==1, "past-frontier norms have only split primes"
        pi=gprimes_dividing(q)[0]; pib=conj(pi)
        a1,a1b,a2,a2b=gval(z1,pi),gval(z1,pib),gval(z2,pi),gval(z2,pib)
        assert a1*a1b==0 and a2*a2b==0 and a1+a1b==a2+a2b==v     # each root divisible by only one of pi, pibar
        (ag if (a1>0)==(a2>0) else dis).append(v)
    return ag,dis
def gcdl(l):
    g=0
    for x in l: g=gcd(g,x)
    return g
def level_star(z1,z2):
    ag,dis=agree_split(z1,z2)
    assert ag and dis, "non-degenerate: some prime agrees and some disagrees"
    return 1+max(v2(gcdl(ag)),v2(gcdl(dis)))
def psi_full(z,p,e,I): return pow((z[0]+z[1]*I)%p,(p-1)>>e,p)
def a_type_prime(pq,e,bound,prim=False):
    N=norm(pq[0]); step=2**(e+2)
    for p in range(step+1,bound,step):
        if N%p==0 or not mr_prime(p): continue
        I=fast_sqrtm1(p); x1,x1b,x2,x2b=[psi_full(z,p,e,I) for z in (pq[0],conj(pq[0]),pq[1],conj(pq[1]))]
        if x1==x1b and x2==x2b and (x1+x2)%p==0 and not (prim and pow(x1,4,p)==1): return p
    return None
from collections import Counter
allp=pairs+sqp; es=Counter(); found=0; none_below=0; worst=0
for pq in allp:
    es_=level_star(*pq); es[es_]+=1
    p=a_type_prime(pq,es_,4*10**6); assert p is not None; found+=1; worst=max(worst,p)
    if es_>=2:   # one level lower: no prime (the "only if"), searched to 2*10^5
        assert a_type_prime(pq,es_-1,2*10**5) is None; none_below+=1
print(f"9a. structure + level formula: {len(allp)} pairs, e* counts {dict(sorted(es.items()))}; prime found at e* for all {found} (largest {worst}); none at e*-1 for {none_below}. ok")

# 9b. Random past-frontier pairs built prime by prime (agree / disagree, exponents up to 8): formula vs prime search.
rng=random.Random(99); SPL=[q for q in range(5,200,4) if isprime(q)]; tested=0; ec=Counter()
def gpw(z,k):
    w=(1,0)
    for _ in range(k): w=gmul(w,z)
    return w
while tested<60:
    qs=rng.sample(SPL,rng.choice((2,2,3))); z1=(1,0); z2=(1,0); kinds=[]
    for q in qs:
        pi=gprimes_dividing(q)[0]; v=rng.choice((1,2,2,4,4,8)) if q<40 else rng.choice((1,2))
        ag=rng.random()<.5; kinds.append(ag)
        z1=gmul(z1,gpw(pi,v)); z2=gmul(z2,gpw(pi if ag else conj(pi),v))
    if all(kinds) or not any(kinds): continue
    z2=gmul(z2,rng.choice(((1,0),(0,1),(-1,0),(0,-1))))
    if not past_frontier(z1,z2) or norm(z1)>10**12: continue
    es_=level_star(z1,z2)
    if es_>4: continue
    ec[es_]+=1; tested+=1
    p=a_type_prime((z1,z2),es_,3*10**7); assert p is not None, (z1,z2,es_)
    if es_>=2: assert a_type_prime((z1,z2),es_-1,10**5) is None
print(f"9b. {tested} random past-frontier pairs (2-3 primes, exponents up to 8), e* counts {dict(sorted(ec.items()))}: prime at e*, none at e*-1. ok")

# 9c. Members with general psi values (any 2^e-th root of unity, not only mu_4): A1 = A2, B1, B2 free.
rng=random.Random(77); mem=vt=0; nonmu4=0
cases=[(pq,False) for pq in allp[::7]]+[(pq,False) for pq in allp if level_star(*pq)==3]
for pq,prim in cases:
    es_=level_star(*pq); p=a_type_prime(pq,es_,4*10**6,prim); D=p-1; s,m=split2(D); t_=s-es_+1
    I=fast_sqrtm1(p)
    if psi_full(pq[0],p,es_,I) not in (1,p-1,I,p-I): nonmu4+=1
    cls=[m*2**(t_-1)*kk%D for kk in range(1,2**(s-t_+1),2)]
    for _ in range(2):
        A=(2**(t_-3))*(2*rng.randint(-10**4,10**4)+1)   # m*A1 + m*A2 = 2^(t-2) mod 2^(t-1) with m odd
        t=[((m*A,m*rng.randint(-10**5,10**5)),pq[0]),((m*A,m*rng.randint(-10**5,10**5)),pq[1])]
        a=rng.choice([x for x in range(-99,100,2) if gcd(x,p*m)==1])
        for r in cls: assert S_split(t,p,r)==0
        for n in range(min(2*D,3000)):
            if u_mod(n,t,a,D)==0: assert n%D in cls
        for n in range(12): assert exact_u(n,t,a)!=0
        for _ in range(3):
            r=rng.choice(cls); sv=rng.randrange(0,3); mm=p**(sv+1); x=(p**sv*rng.randrange(1,p))%mm
            n=r+D*(((x-r)*pow(D,-1,mm))%mm)+D*mm*rng.randrange(1,10**6)
            assert v_p(u_mod(n,t,a,p**5),p,5)==v_p(n,p,5)==sv; vt+=1
        mem+=1
print(f"9c. {mem} members at their e* prime ({nonmu4} pairs with psi values outside mu_4): S(r) = 0 mod p^12 at every allowed class, zeros mod D only there, no zero for n < 12, {vt} valuation tests. ok")


# 9d. B-type version: psi(zbar_j) = -psi(z_j), psi(z2) = +-psi(z1); then B2 = -+B1 and A1, A2 are free apart from
#     the pinning class of A1 + A2. Level formula e_B* = 1 + min(v2(g+), v2(g-)).
def b_type_prime(pq,e,bound):
    N=norm(pq[0]); step=2**(e+2)
    for p in range(step+1,bound,step):
        if N%p==0 or not mr_prime(p): continue
        I=fast_sqrtm1(p); x1,x1b,x2,x2b=[psi_full(z,p,e,I) for z in (pq[0],conj(pq[0]),pq[1],conj(pq[1]))]
        if (x1+x1b)%p==0 and (x2+x2b)%p==0 and (x1==x2 or (x1+x2)%p==0): return p,I
    return None
rng=random.Random(41); eb=Counter(); bm=0
for pq in allp:
    ag,dis=agree_split(*pq); ebs=1+min(v2(gcdl(ag)),v2(gcdl(dis))); eb[ebs]+=1
    res=b_type_prime(pq,ebs,4*10**6); assert res is not None
    if ebs>=2: assert b_type_prime(pq,ebs-1,2*10**5) is None
    if bm<40:
        p,I=res; D=p-1; s,m=split2(D); t_=s-ebs+1
        sg=1 if psi_full(pq[0],p,ebs,I)==psi_full(pq[1],p,ebs,I) else -1
        cls=[m*2**(t_-1)*kk%D for kk in range(1,2**(s-t_+1),2)]
        while True:
            A1,A2=rng.randint(-10**5,10**5),rng.randint(-10**5,10**5)
            if (m*(A1+A2))%2**(t_-1)==(2**(t_-2))%2**(t_-1): break
        B=rng.randint(-10**5,10**5)
        t=[((m*A1,m*B),pq[0]),((m*A2,-sg*m*B),pq[1])]
        for r in cls: assert S_split(t,p,r)==0
        for n in range(min(2*D,3000)):
            if u_mod(n,t,1,D)==0: assert n%D in cls
        for n in range(12): assert exact_u(n,t,1)!=0
        bm+=1
print(f"9d. B-type: e_B* = 1 + min(v2(g+), v2(g-)) on all {len(allp)} pairs (counts {dict(sorted(eb.items()))}), prime at e_B*, none at e_B*-1; {bm} members (A1, A2 free in their class, B2 = -+B1) pass. ok")

# ---------- 10. Theorem 10: which character patterns occur, for any number of roots (linear algebra mod 2^e).
def exp_rows(zs):
    """rows = exponent vectors of z over the Gaussian primes dividing any z (units dropped), columns listed once."""
    cols=[]
    for z in zs:
        for q in factor(norm(z)):
            if q==2: continue
            for pi in (gprimes_dividing(q) if q%4==1 else [(q,0)]):
                if not any(assoc(pi,c) for c in cols): cols.append(pi)
    return [[gval(z,c) for c in cols] for z in zs]
def predicted(zs,e):
    rows=exp_rows(zs); M=2**e; gens=[tuple(r[j]%M for r in rows) for j in range(len(rows[0]))]
    S={tuple([0]*len(zs))}
    for g in gens:
        new=set(S)
        for _ in range(M):
            new|={tuple((a+b)%M for a,b in zip(x,g)) for x in new}
        S=new
    return S
def realized(zs,e,bound):
    N=1
    for z in zs: N*=norm(z)
    step=2**(e+2); out=set(); M=2**e
    for p in range(step+1,bound,step):
        if N%p==0 or not mr_prime(p): continue
        I=fast_sqrtm1(p); g=next(x for x in range(2,p) if pow(x,(p-1)//2,p)!=1); z0=pow(g,(p-1)//M,p)
        lg={pow(z0,k,p):k for k in range(M)}
        out.add(tuple(lg[psi_full(z,p,e,I)] for z in zs))
    return out
rng=random.Random(10); rep=[]
for e,bound,ntr in ((1,2*10**5,12),(2,3*10**6,4)):
    done=0
    while done<ntr:
        k=3; zs=[]
        while len(zs)<k:
            z=(rng.randint(-40,40),rng.randint(-40,40))
            if norm(z)%2 and norm(z)>1: zs+= [z]
        roots=[w for z in zs for w in (z,conj(z))]
        pr=predicted(roots,e)
        if e==2 and len(pr)>1024: continue
        rl=realized(roots,e,bound)
        assert rl<=pr, (zs,e)            # nothing outside the linear-algebra prediction occurs
        assert rl==pr, (zs,e,len(rl),len(pr))   # and with enough primes, everything predicted occurs
        rep.append(len(pr)); done+=1
print(f"10. patterns of (psi(z_j), psi(zbar_j)) for {len(rep)} random 3-root sets (e = 1 and 2): primes realize exactly the subgroup predicted by the exponent matrix mod 2^e (sizes {sorted(rep)}). ok")

print(f"All checks passed in {time.time()-T0:.0f} s.")
