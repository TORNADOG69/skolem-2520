#!/usr/bin/env python3
"""Checker for Skolem-Mod5-Family-2026-12-13.md.
Two explicit infinite families of zero-free sequences
    u(n) = a*n + sum_j 2 Re(c_j z_j^n),  c_j = A_j + B_j i,  z_j Gaussian integers,
proved with one congruence (mod 4 or mod 8) and one joint anchor (p = 5 or p = 3).
Run: python3 -I check_skolem_mod5_family.py   (about a minute)"""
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
def leg(x,p):
    x%=p
    return 0 if x==0 else (1 if pow(x,(p-1)//2,p)==1 else -1)

# ---------- 1. Lemma: odd norm => z^2 = 1 mod 2, so for even n, Re(c z^n) = A mod 2.
for a,b in itertools.product(range(2),repeat=2):
    if (a*a+b*b)%2==1: assert gpow((a,b),2,2)==(1,0)
# Lemma: odd norm => z^4 = 1 mod 4.
for a,b in itertools.product(range(4),repeat=2):
    if (a*a+b*b)%2==1: assert gpow((a,b),4,4)==(1,0)
print("1. odd norm: z^2 = 1 mod 2 and z^4 = 1 mod 4 (exhaustive). ok")

# ---------- 2. Mod 4 pinning (Theorem 1): a odd, sum A_j odd => u(n) = 0 mod 4 only for n = 2 mod 4.
# Exhaustive for k = 1, 2, 3 terms over a mod 4, A_j, B_j mod 2 (u mod 4 depends on c mod 2), z_j mod 4 with odd norm, n mod 8.
Z4=[(a,b) for a in range(4) for b in range(4) if (a*a+b*b)%2]
cnt=0
for k in (1,2,3):
    for a in (1,3):
        for zs in itertools.product(Z4,repeat=k):
            for cs in itertools.product(itertools.product(range(2),repeat=2),repeat=k):
                sA=sum(c[0] for c in cs)%2
                t=list(zip(cs,zs))
                for n in range(8):
                    z0=u_mod(n,t,a,4)==0
                    if sA==1: assert (not z0) or n%4==2
                    cnt+=1
print(f"2. mod 4: a odd and A_1+...+A_k odd force every zero mod 4 into n = 2 mod 4 ({cnt} cases, k = 1, 2, 3). ok")

# Mod 8 pinning (Theorem 2): a odd, sum A_j = 2 mod 4 => u(n) = 0 mod 8 only for n = 4 mod 8.
# z^8 = 1 mod 8 for odd norm, so u mod 8 depends on n mod 8, c mod 4, z mod 8. Exhaustive for k = 1, 2.
Z8=[(a,b) for a in range(8) for b in range(8) if (a*a+b*b)%2]
for z in Z8: assert gpow(z,8,8)==(1,0)
C4=list(itertools.product(range(4),repeat=2))
cnt=0
for k in (1,2):
    for zs in itertools.product(Z8,repeat=k):
        pw=[[gpow(z,n,8) for n in range(8)] for z in zs]
        for cs in itertools.product(C4,repeat=k):
            if sum(c[0] for c in cs)%4!=2: continue
            for n in range(8):
                base=sum(2*((c[0]*w[n][0]-c[1]*w[n][1])) for c,w in zip(cs,pw))
                for a in (1,3,5,7):
                    if (a*n+base)%8==0: assert n%8==4
                    cnt+=1
print(f"2b. mod 8: a odd and A_1+...+A_k = 2 mod 4 force every zero mod 8 into n = 4 mod 8 ({cnt} cases, k = 1, 2; z^8 = 1 mod 8). ok")

# ---------- 3. Character lemma at a split prime p: (phi(z)/p)(phi(conj z)/p) = (N(z)/p).
for p in (5,13,17,29,37):
    I=[y for y in range(p) if y*y%p==p-1][0]
    for a,b in itertools.product(range(p),repeat=2):
        N=(a*a+b*b)%p
        if N==0: continue
        assert leg(a+b*I,p)*leg(a-b*I,p)==leg(N,p)
# Inert p = 3: the quadratic character of z in F_9 is z^4 = N(z)^... ; check z^4 = (N(z)/3) in F_9.
for a,b in itertools.product(range(3),repeat=2):
    N=(a*a+b*b)%3
    if N==0: continue
    w=gpow((a,b),4,3)
    assert w==(leg(N,3)%3,0)
print("3. character lemmas: split p: chi(z) chi(conj z) = (N(z)/p); inert p = 3: z^4 = (N(z)/3) in F_9 (exhaustive). ok")

# ---------- 4. Joint anchor at p (PR #18), Teichmuller cancellation, verified numerically.
# Theorem 1: p = 5, D = 4, r = 2, i -> I5 in Z_5 with I5 = 2 mod 5. eps_j = (phi(z_j)/5).
I5=2
def eps5(z): return leg(z[0]+z[1]*I5,5)
def thm1_member(k,R):
    while True:
        zs=[]
        while len(zs)<k:
            z=(random.randint(-R,R),random.randint(-R,R))
            N=norm(z)
            if N>1 and N%2==1 and N%5 in (2,3): zs.append(z)
        e=[eps5(z) for z in zs]
        A=[random.randint(-10**6,10**6) for _ in range(k)]
        if sum(A)%2==0: A[0]+=1
        B=[random.randint(-10**6,10**6) for _ in range(k)]
        # need sum e_j B_j = 0: solve for last B (coefficient e_k = +-1)
        B[-1]=-e[-1]*sum(e[j]*B[j] for j in range(k-1))
        a=random.choice([x for x in range(-99,100) if x%2 and x%5])
        t=[((A[j],B[j]),zs[j]) for j in range(k)]
        assert sum(e[j]*B[j] for j in range(k))==0
        return t,a
# Theorem 2: p = 3 inert, D = 8, r = 4. eps_j = (N(z_j)/3). Conditions: a odd, 3 does not divide a,
# sum A_j = 2 mod 4, sum eps_j A_j = 0.
def thm2_member(k,R):
    while True:
        zs=[]
        while len(zs)<k:
            z=(random.randint(-R,R),random.randint(-R,R))
            N=norm(z)
            if N>1 and N%2==1 and N%3: zs.append(z)
        e=[leg(norm(z),3) for z in zs]
        if len(set(e))<2: continue
        # pick A with sum e A = 0 and sum A = 2 mod 4
        for _ in range(1000):
            A=[random.randint(-10**6,10**6) for _ in range(k)]
            j=next(i for i in range(k) if e[i]!=e[0])
            A[0]=-e[0]*sum(e[i]*A[i] for i in range(1,k))
            if sum(A)%4==2: break
        else: continue
        assert sum(e[i]*A[i] for i in range(k))==0
        B=[random.randint(-10**6,10**6) for _ in range(k)]
        a=random.choice([x for x in range(-99,100) if x%2 and x%3])
        return [((A[i],B[i]),zs[i]) for i in range(k)],a
def S_anchor(t,p,D,r,I=None):
    # S(r) mod p^K via Teichmuller: omega(x) = lim x^(p^m); compute mod p^K with K digits
    K=12; M=p**K
    def teich(x):  # x Gaussian mod M (as pair), in Z_p (split) or Z_p[i] (inert)
        for _ in range(K+1): x=gpow(x,p,M)
        return x
    s=(0,0)
    for c,z in t:
        for cc,zz in ((c,z),(conj(c),conj(z))):
            if I is not None:  # split: map to Z_p via i -> lift of I
                Ih=I
                for _ in range(K+2): Ih=(Ih-(Ih*Ih+1)*pow(2*Ih,-1,M))%M
                val=(zz[0]+zz[1]*Ih)%M; w=pow(val,p**(K+1),M); w=pow(w,r,M)
                cv=(cc[0]+cc[1]*Ih)%M; s=((s[0]+cv*w)%M,0)
            else:
                w=gpow(teich(zz),r,M); s=gmul(s,(1,0),M); add=gmul(cc,w,M); s=((s[0]+add[0])%M,(s[1]+add[1])%M)
    return s
random.seed(2026)
for name,gen,p,D,r,I,M_pin in (("Theorem 1",thm1_member,5,4,2,I5,4),("Theorem 2",thm2_member,3,8,4,None,8)):
    tests=0; vals=0
    for k in (1,2,3) if name=="Theorem 1" else (2,3):
        for trial in range(60):
            t,a=gen(k,40)
            assert S_anchor(t,p,D,r,I)==(0,0)
            # all zeros mod the pinning modulus are in class r mod D
            for n in range(64):
                if u_mod(n,t,a,M_pin)==0: assert n%D==r
            # exact: no zero for 0 <= n < 60
            for n in range(60): assert exact_u(n,t,a)!=0
            # valuations: v_p(u(n)) = v_p(n) for n = r mod D
            for _ in range(5):
                s=random.randrange(0,5); m=p**(s+1)
                x=(p**s*random.randrange(1,p))%m
                n=r+D*(((x-r)*pow(D,-1,m))%m)+D*m*random.randrange(1,10**9)
                assert v_p(u_mod(n,t,a,p**8),p,8)==v_p(n,p,8)==s
                vals+=1
            tests+=1
    print(f"4. {name}: {tests} random members (k terms, coefficients up to 10^6): exact anchor sum S({r}) = 0 mod {p}^12, zeros mod {M_pin} only in class {r} mod {D}, no zero for n < 60, {vals} valuation tests. ok")

# ---------- 5. Controls: break each hypothesis and watch zeros mod the pinning modulus or the anchor fail.
random.seed(7); brokeA=brokeB=0
for _ in range(200):
    t,a=thm1_member(2,40)
    (A1,B1),z1=t[0]; t2=[((A1+1,B1),z1),t[1]]          # sum A now even
    if any(u_mod(n,t2,a,4)==0 and n%4!=2 for n in range(8)): brokeA+=1
    t3=[((A1,B1+1),z1),t[1]]                           # anchor sum now nonzero
    if S_anchor(t3,5,4,2,I5)!=(0,0): brokeB+=1
assert brokeA==200 and brokeB==200
print("5. controls: changing A1 by 1 always moves a zero class mod 4 off n = 2; changing B1 by 1 always breaks the anchor. ok")

# ---------- 6. Which past-frontier equal-norm root pairs does Theorem 1 cover?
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
odd=[pq for pq in pairs if norm(pq[0])%2]
cov=[pq for pq in pairs if norm(pq[0])%2 and norm(pq[0])%5 in (2,3)]
print(f"6. past-frontier equal-norm pairs with norm < 3000: {len(pairs)}; Theorem 1 gives a three-parameter zero-free family for {len(cov)} of them (norm odd and = 2 or 3 mod 5), e.g. {cov[0]} with norm {norm(cov[0][0])}. ok")
# ---------- 7. Theorem 3 (general split p = 1 mod 4, p - 1 = 2^s m, m odd).
# Lemma: odd norm => z^(2^k) = 1 mod 2^k.
for k in range(1,6):
    M=2**k
    for a_,b_ in itertools.product(range(M),repeat=2):
        if (a_*a_+b_*b_)%2: assert gpow((a_,b_),2**k,M)==(1,0)
# 2-power pinning: a odd, sum A = 2^(s-2) mod 2^(s-1) => zeros mod 2^s only at n = 2^(s-1) mod 2^s. Exhaustive k = 1, 2 for s = 2, 3, 4.
cnt=0
for s_ in (2,3,4):
    M=2**s_; Zs=[(x,y) for x in range(M) for y in range(M) if (x*x+y*y)%2]
    Cs=list(itertools.product(range(M//2),repeat=2))
    for k in (1,2):
        zl=Zs if k==1 or s_<4 else random.Random(s_).sample(Zs,24)
        for zs in itertools.product(zl,repeat=k):
            pw=[[gpow(z,n,M) for n in range(M)] for z in zs]
            for cs in itertools.product(Cs,repeat=k):
                if sum(c[0] for c in cs)%(M//2)!=2**(s_-2)%(M//2): continue
                for n in range(M):
                    base=sum(2*((c[0]*w[n][0]-c[1]*w[n][1])) for c,w in zip(cs,pw))
                    for a in (1,3):
                        if (a*n+base)%M==0: assert n%M==M//2
                        cnt+=1
print(f"7a. z^(2^k) = 1 mod 2^k for odd norm (k <= 5), and 2-power pinning mod 2^s for s = 2, 3, 4 ({cnt} cases; s = 4, k = 2 on a sample of z). ok")
def thm3_member(p,k,R):
    D=p-1; s_=(D&-D).bit_length()-1; m=D>>s_
    I=[y for y in range(p) if y*y%p==p-1][0]
    zs=[]
    while len(zs)<k:
        z=(random.randint(-R,R),random.randint(-R,R)); N=norm(z)
        if N>1 and N%2 and leg(N,p)==-1: zs.append(z)
    e=[leg(z[0]+z[1]*I,p) for z in zs]
    while True:
        A=[m*random.randint(-10**5,10**5) for _ in range(k)]
        A[0]+=m*((2**(s_-2)-sum(A))*pow(m,-1,2**(s_-1)) % 2**(s_-1))
        if sum(A)%2**(s_-1)==2**(s_-2)%2**(s_-1): break
    B=[m*random.randint(-10**5,10**5) for _ in range(k)]
    B[-1]=-e[-1]*sum(e[j]*B[j] for j in range(k-1))
    a=random.choice([x for x in range(-199,200) if x%2 and gcd(x,p*m)==1])
    return [((A[j],B[j]),zs[j]) for j in range(k)],a,I,D
random.seed(3); tests=vals=0
for p in (13,17,29,37,41,53,61,73,89,97):
    for k in (1,2,3):
        for _ in range(6):
            t,a,I,D=thm3_member(p,k,30); r=D//2
            assert S_anchor(t,p,D,r,I)==(0,0)
            for n in range(2*D):
                if u_mod(n,t,a,D)==0: assert n%D==r
            for n in range(40): assert exact_u(n,t,a)!=0
            for _ in range(3):
                sv=random.randrange(0,3); mm=p**(sv+1); x=(p**sv*random.randrange(1,p))%mm
                n=r+D*(((x-r)*pow(D,-1,mm))%mm)+D*mm*random.randrange(1,10**6)
                assert v_p(u_mod(n,t,a,p**5),p,5)==v_p(n,p,5)==sv; vals+=1
            tests+=1
print(f"7b. Theorem 3 at p = 13, 17, 29, 37, 41, 53, 61, 73, 89, 97: {tests} random members (k = 1, 2, 3): anchor sum 0 mod p^12, zeros mod D only in class D/2, no zero for n < 40, {vals} valuation tests. ok")
oddns=[pq for pq in pairs if norm(pq[0])%2 and int(norm(pq[0])**.5)**2!=norm(pq[0])]
def first_p(N):
    p=5
    while True:
        if p%4==1 and all(p%q for q in range(2,int(p**.5)+1)) and leg(N,p)==-1: return p
        p+=4
ps=[first_p(norm(pq[0])) for pq in oddns]
print(f"7c. {len(oddns)} of the {len(pairs)} past-frontier pairs below norm 3000 have odd non-square norm; each gets a Theorem 3 family, at the smallest split prime with (N/p) = -1 (largest needed: {max(ps)}). ok")
# ---------- 8. Theorem 3' (condition 3 replaced): z_j^(2^s) = 1 mod m for every j, and sum_j Re(c_j z_j^(2^(s-1))) = 0 mod m.
def thm3b_member(p,k,R):
    D=p-1; s_=(D&-D).bit_length()-1; m=D>>s_; h=2**(s_-1)
    I=[y for y in range(p) if y*y%p==p-1][0]
    while True:
        zs=[]
        for _ in range(200000):
            if len(zs)==k: break
            z=(random.randint(-R,R),random.randint(-R,R)); N=norm(z)
            if N>1 and N%2 and leg(N,p)==-1 and gcd(N,m)==1 and gpow(z,2**s_,m)==(1%m,0): zs.append(z)
        e=[leg(z[0]+z[1]*I,p) for z in zs]
        A=[random.randint(-10**5,10**5) for _ in range(k)]
        A[0]+=(2**(s_-2)-sum(A))%2**(s_-1)
        B=[random.randint(-10**5,10**5) for _ in range(k)]
        B[-1]=-e[-1]*sum(e[j]*B[j] for j in range(k-1))
        X0=gpow(zs[0],h,m)[0]
        if gcd(X0,m)!=1: continue
        K=sum(gmul((A[j],B[j]),gpow(zs[j],h,m),m)[0] for j in range(k))%m
        # add delta to A0 with delta = 0 mod 2^(s-1) and delta*X0 = -K mod m
        dlt=2**(s_-1)*((-K)*pow(X0*2**(s_-1),-1,m)%m); A[0]+=dlt
        assert sum(gmul((A[j],B[j]),gpow(zs[j],h,m),m)[0] for j in range(k))%m==0
        assert sum(A)%2**(s_-1)==2**(s_-2)%2**(s_-1)
        if all(A[j]%m==0 and B[j]%m==0 for j in range(k)): continue   # want members outside Theorem 3's condition 3
        a=random.choice([x for x in range(-199,200) if x%2 and gcd(x,p*m)==1])
        return [((A[j],B[j]),zs[j]) for j in range(k)],a,I,D
random.seed(5); tests=vals=0
for p in (13,29,61):
    for k in (2,3):   # k = 1 forces c = 0 mod m, which is Theorem 3 already
        for _ in range(6):
            t,a,I,D=thm3b_member(p,k,40); r=D//2
            assert S_anchor(t,p,D,r,I)==(0,0)
            for n in range(4*D):
                if u_mod(n,t,a,D)==0: assert n%D==r
            for n in range(40): assert exact_u(n,t,a)!=0
            for _ in range(3):
                sv=random.randrange(0,3); mm=p**(sv+1); x=(p**sv*random.randrange(1,p))%mm
                n=r+D*(((x-r)*pow(D,-1,mm))%mm)+D*mm*random.randrange(1,10**6)
                assert v_p(u_mod(n,t,a,p**5),p,5)==v_p(n,p,5)==sv; vals+=1
            tests+=1
print(f"8. Theorem 3' at p = 13, 29, 61: {tests} random members with c not divisible by m: anchor sum 0, zeros mod D only in class D/2, no zero for n < 40, {vals} valuation tests. ok")
# ---------- 9. Theorem 4 (any inert q = 3 mod 4, q^2 - 1 = 2^s m): eps_j = (N(z_j)/q), c_j = 0 mod m,
# sum A = 2^(s-2) mod 2^(s-1), sum eps_j A_j = 0, a odd and prime to q m, N(z_j) odd and prime to q.
for q in (3,7,11):   # character lemma: z^((q^2-1)/2) = (N(z)/q) in F_{q^2}
    for x,y in itertools.product(range(q),repeat=2):
        N=(x*x+y*y)%q
        if N: assert gpow((x,y),(q*q-1)//2,q)==(leg(N,q)%q,0)
def thm4_member(q,k,R):
    D=q*q-1; s_=(D&-D).bit_length()-1; m=D>>s_
    while True:
        zs=[]
        while len(zs)<k:
            z=(random.randint(-R,R),random.randint(-R,R)); N=norm(z)
            if N>1 and N%2 and N%q: zs.append(z)
        e=[leg(norm(z),q) for z in zs]
        if len(set(e))<2: continue
        for _ in range(1000):
            A=[m*random.randint(-10**5,10**5) for _ in range(k)]
            A[0]=-e[0]*sum(e[i]*A[i] for i in range(1,k))
            if sum(A)%2**(s_-1)==2**(s_-2)%2**(s_-1): break
        else: continue
        B=[m*random.randint(-10**5,10**5) for _ in range(k)]
        a=random.choice([x for x in range(-199,200) if x%2 and gcd(x,q*m)==1])
        return [((A[i],B[i]),zs[i]) for i in range(k)],a,D
random.seed(9); tests=vals=0
for q in (7,11,19):
    for k in (2,3):
        for _ in range(6):
            t,a,D=thm4_member(q,k,30); r=D//2
            assert S_anchor(t,q,D,r,None)==(0,0)
            for n in range(2*D):
                if u_mod(n,t,a,D)==0: assert n%D==r
            for n in range(40): assert exact_u(n,t,a)!=0
            for _ in range(3):
                sv=random.randrange(0,3); mm=q**(sv+1); x=(q**sv*random.randrange(1,q))%mm
                n=r+D*(((x-r)*pow(D,-1,mm))%mm)+D*mm*random.randrange(1,10**6)
                assert v_p(u_mod(n,t,a,q**5),q,5)==v_p(n,q,5)==sv; vals+=1
            tests+=1
print(f"9. Theorem 4 (inert q): character lemma at q = 3, 7, 11 (exhaustive); {tests} random members at q = 7, 11, 19: anchor sum 0 mod q^12, zeros mod D only in class D/2, no zero for n < 40, {vals} valuation tests. ok")
# ---------- 10. Theorem 5: sum A_j = 0 (so u(0) = 0). Then n = 0 is the only zero.
# 2-power pinning with sum A = 0 mod 2^(s-1): zeros mod 2^s only at n = 0 mod 2^s. Exhaustive k = 1, 2 for s = 2, 3 (s = 4 on a sample).
cnt=0
for s_ in (2,3,4):
    M=2**s_; Zs=[(x,y) for x in range(M) for y in range(M) if (x*x+y*y)%2]
    Cs=list(itertools.product(range(M//2),repeat=2))
    for k in (1,2):
        zl=Zs if k==1 or s_<4 else random.Random(s_+10).sample(Zs,24)
        for zs in itertools.product(zl,repeat=k):
            pw=[[gpow(z,n,M) for n in range(M)] for z in zs]
            for cs in itertools.product(Cs,repeat=k):
                if sum(c[0] for c in cs)%(M//2): continue
                for n in range(M):
                    base=sum(2*((c[0]*w[n][0]-c[1]*w[n][1])) for c,w in zip(cs,pw))
                    for a in (1,3):
                        if (a*n+base)%M==0: assert n%M==0
                        cnt+=1
def thm5_member(p,k,R):
    D=p-1 if p%4==1 else p*p-1; s_=(D&-D).bit_length()-1; m=D>>s_
    zs=[]
    while len(zs)<k:
        z=(random.randint(-R,R),random.randint(-R,R)); N=norm(z)
        if N>1 and N%2 and N%p: zs.append(z)
    A=[m*random.randint(-10**5,10**5) for _ in range(k)]; A[-1]=-sum(A[:-1])
    B=[m*random.randint(-10**5,10**5) for _ in range(k)]
    a=random.choice([x for x in range(-199,200) if x%2 and gcd(x,p*m)==1])
    I=[y for y in range(p) if y*y%p==p-1][0] if p%4==1 else None
    return [((A[i],B[i]),zs[i]) for i in range(k)],a,I,D
random.seed(11); tests=vals=0
for p in (3,5,17,13,7):
    for k in (1,2,3):
        for _ in range(6):
            t,a,I,D=thm5_member(p,k,30)
            assert S_anchor(t,p,D,0,I)==(0,0)
            for n in range(2*D):
                if u_mod(n,t,a,D)==0: assert n%D==0
            assert exact_u(0,t,a)==0 and all(exact_u(n,t,a)!=0 for n in range(1,40))
            for _ in range(3):
                sv=random.randrange(0,3); mm=p**(sv+1); x=(p**sv*random.randrange(1,p))%mm
                n=D*((x*pow(D,-1,mm))%mm)+D*mm*random.randrange(1,10**6)
                assert v_p(u_mod(n,t,a,p**5),p,5)==v_p(n,p,5)==sv; vals+=1
            tests+=1
print(f"10. Theorem 5: pinning with sum A = 0 mod 2^(s-1) ({cnt} cases, s = 2, 3, 4); {tests} random members at p = 3, 5, 17, 13, 7: anchor at class 0, zeros mod D only in class 0, n = 0 the only zero below 40, {vals} valuation tests. ok")
print(f"All checks passed. ({time.time()-T0:.0f} s)")
