"""Checker for Skolem-Anchor-Families-2026-12-13.md (extends PR #18).
Run: python3 -I check_skolem_anchor_families.py      (a few minutes)
"""
import sys, time, random, itertools
import numpy as np
from sympy import Matrix

import sys, time, random
from math import gcd
T0=time.time()
def gmul(a,b,M): return ((a[0]*b[0]-a[1]*b[1])%M,(a[0]*b[1]+a[1]*b[0])%M)
def gpow(a,n,M):
    r=(1%M,0); a=(a[0]%M,a[1]%M)
    while n:
        if n&1: r=gmul(r,a,M)
        a=gmul(a,a,M); n>>=1
    return r
def norm(z): return z[0]**2+z[1]**2
def is_prime(n):
    if n<2: return False
    i=2
    while i*i<=n:
        if n%i==0: return False
        i+=1
    return True
def u_mod(n,terms,a,M):
    # u(n) = a*n + sum_j 2Re(c_j z_j^n)
    s=a*n
    for c,z in terms:
        w=gmul(c,gpow(z,n,M),M); s+=2*w[0]
    return s%M
def anchors(terms,p):
    # residues r mod p+1 where p | Re(c_j z_j^r) for all j (requires conj(c)/c in mu4, p inert, p∤N(c)N(z))
    return [r for r in range(p+1) if all(gmul(c,gpow(z,r,p),p)[0]%p==0 for c,z in terms)]
def lcm(a,b): return a*b//gcd(a,b)
def factor(n):
    f={};d=2
    while d*d<=n:
        while n%d==0: f[d]=f.get(d,0)+1; n//=d
        d+=1
    if n>1: f[n]=f.get(n,0)+1
    return f
def closure(M):
    # add q^2-1 for odd primes q | M until closed
    while True:
        add=1
        for q in factor(M):
            if q>2 and M%(q*q-1): add=lcm(add,q*q-1)
        if add==1: return M
        M=lcm(M,add)
def period(M):
    L=M
    for q,e in factor(M).items():
        lam = 4*2**e if q==2 else q**(e-1)*(q*q-1)
        L=lcm(L,lam)
    return L
def exact_u(n,terms,a):
    s=a*n
    for c,z in terms:
        w=(1,0)
        for _ in range(n): w=(w[0]*z[0]-w[1]*z[1], w[0]*z[1]+w[1]*z[0])
        s+=2*(c[0]*w[0]-c[1]*w[1])
    return s
def zero_classes(terms,a,M,n0):
    L=period(M); Z=[]
    ws=[gpow(z,n0,M) for c,z in terms]
    for n in range(n0,n0+L):
        s=a*n
        for (c,z),w in zip(terms,ws): s+=2*(c[0]*w[0]-c[1]*w[1])
        if s%M==0: Z.append(n%L)
        ws=[gmul(w,z,M) for (c,z),w in zip(terms,ws)]
    return Z,L
def gval(z,pi):
    # valuation of Gaussian z at Gaussian prime pi
    v=0; N=norm(pi)
    while True:
        # z/pi = z*conj(pi)/N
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
                    y=int(y2**.5); out+= [(x,y),(x,-y)]; break
    return out
def assoc(a,b):
    w=a
    for _ in range(4):
        if w==b: return True
        w=(-w[1],w[0])
    return False
def conj(z): return (z[0],-z[1])
def past_frontier(z1,z2):
    roots=[z1,conj(z1),z2,conj(z2)]
    for i in range(4):
        for j in range(i+1,4):
            if assoc(roots[i],roots[j]): return False   # ratio a root of unity (degenerate)
    if norm(z1)!=norm(z2): return False
    for pi in gprimes_dividing(norm(z1)*norm(z2)):
        units=sum(1 for r in roots if gval(r,pi)==0)
        if units<2: return False   # <=2 dominant roots at pi: decidable
    return True
BIG=10**3
def spf_table(n):
    s=list(range(n+1))
    for i in range(2,int(n**.5)+1):
        if s[i]==i:
            for j in range(i*i,n+1,i):
                if s[j]==j: s[j]=i
    return s
SPF=spf_table(5_000_000)
def fac(n):
    d={}
    p=2
    while n>=len(SPF):
        while p*p<=n and n%p: p+=1
        if p*p>n: d[n]=d.get(n,0)+1; return d
        d[p]=d.get(p,0)+1; n//=p
    while n>1:
        q=SPF[n]; d[q]=d.get(q,0)+1; n//=q
    return d
def uval(n,terms,M):
    s=n
    for c,z in terms:
        w=gmul(c,gpow(z,n,M),M); s+=2*w[0]
    return s%M
class Prof:
    """eventual zero residues of u(n)=n+2sum Re(c z^n): 2-adic set, odd primes unique given lower residues"""
    def __init__(s,terms):
        s.t=terms; s.cache={}; s.two={1:{0}}
    def twoset(s,e):
        k=max(s.two)
        while k<e:
            S=set()
            for r in s.two[k]:
                for b in (0,1):
                    m=r+(b<<k); M=2**(k+1)
                    if uval(m+BIG*M*2**8*64,s.t,M)==0: S.add(m)  # large rep, same class mod 2^(k+1)
            k+=1; s.two[k]=S
            if not S: return S
        return {r%2**e for r in s.two[k]}
    def nu(s,q,e,b2):
        """residue mod q^e for 2-adic branch b2 (residue mod 2^E)"""
        key=(q,b2[1])
        if key in s.cache and s.cache[key][0]>=e: return s.cache[key][1]%q**e
        if q==2:
            assert e<=48
            return b2[0]%2**e
        D=q*q-1 if q%4==3 else q-1
        r,gm=0,1
        for qq,a in fac(D).items():
            val=s.nu(qq,a,b2); mod=qq**a
            t=((val-r)*pow(gm,-1,mod))%mod; r+=gm*t; gm*=mod
        def n_of(t,mod): return r+gm*(((t-r)*pow(gm,-1,mod))%mod)+gm*mod*BIG
        t=0
        for j in range(1,e+1):
            mod=q**j
            val=uval(n_of(t,mod),s.t,mod)
            if val%q**(j-1): return None
            t+=((-(val//q**(j-1)))%q)*q**(j-1)
            if uval(n_of(t,mod),s.t,mod)!=0: return None
        s.cache[key]=(e,t); return t
    def zhat_mod(s,m,b2):
        r,gm=0,1
        for q,a in fac(m).items():
            val=s.nu(q,a,b2)
            if val is None: return None
            mod=q**a; t=((val-r)*pow(gm,-1,mod))%mod; r+=gm*t; gm*=mod
        return r


from sympy import cyclotomic_poly, Poly, symbols
X=symbols('x')
_phi={}
def Phi(m):
    if m not in _phi: _phi[m]=[int(c) for c in Poly(cyclotomic_poly(m,X),X).all_coeffs()][::-1]  # low->high
    return _phi[m]
def reduce_cyc(coeffs,m):
    """coeffs: dict exp->int with exp<m. Return True iff sum c x^e == 0 mod Phi_m."""
    P=Phi(m); d=len(P)-1
    a=[0]*m
    for e,c in coeffs.items(): a[e%m]+=c
    for k in range(m-1,d-1,-1):
        c=a[k]
        if c:
            for j in range(d+1): a[k-d+j]-=c*P[j]
    return all(v==0 for v in a[:d])
# ---- field helpers
def fmul(a,b,p): return ((a[0]*b[0]-a[1]*b[1])%p,(a[0]*b[1]+a[1]*b[0])%p)
def fpow(a,n,p):
    r=(1,0)
    while n:
        if n&1: r=fmul(r,a,p)
        a=fmul(a,a,p); n>>=1
    return r
def primfac(n):
    f=[];d=2
    while d*d<=n:
        if n%d==0:
            f.append(d)
            while n%d==0: n//=d
        d+=1
    if n>1: f.append(n)
    return f
def order_el(v,one,mul_pow,D):
    o=D
    for q in primfac(D):
        while o%q==0 and mul_pow(v,o//q)==one: o//=q
    return o
from math import gcd
def lcm(a,b): return a*b//gcd(a,b)
MMAX=20000
def joint_exact(t,p,r):
    """S(r)=sum_j c_j w(z_j)^r + conj(c_j) w(conj z_j)^r == 0 exactly? Returns (mod_p_zero, exact or None if m too big)."""
    if p%4==1:
        D=p-1; I=next(x for x in range(2,p) if (x*x+1)%p==0)
        phi=lambda w:(w[0]+w[1]*I)%p
        terms=[]
        for c,z in t:
            terms.append((c,pow(phi(z),r,p))); terms.append(((c[0],-c[1]),pow(phi((z[0],-z[1])),r,p)))
        s=sum(phi(c)*v for c,v in terms)%p
        if s: return (False,False)
        v0inv=pow(terms[0][1],-1,p); terms=[(c,v*v0inv%p) for c,v in terms]   # S=0 iff S/v0=0
        pw=lambda v,n:pow(v,n,p); one=1; ivals=[v for c,v in terms]+[I]
        m=1
        for v in ivals: m=lcm(m,order_el(v,one,pw,D))
        if m>MMAX: return (True,None)
        g=next(g for g in range(2,p) if all(pow(g,D//q,p)!=1 for q in primfac(D)))
        h=pow(g,D//m,p); logs={}; x=1
        for k in range(m): logs[x]=k; x=x*h%p
    else:
        D=p*p-1
        terms=[]
        for c,z in t:
            v=fpow((z[0]%p,z[1]%p),r,p); terms.append((c,v)); terms.append(((c[0],-c[1]),(v[0],(-v[1])%p)))
        s=(0,0)
        for c,v in terms: w=fmul((c[0]%p,c[1]%p),v,p); s=((s[0]+w[0])%p,(s[1]+w[1])%p)
        if s!=(0,0): return (False,False)
        v0inv=fpow(terms[0][1],D-1,p); terms=[(c,fmul(v,v0inv,p)) for c,v in terms]   # S=0 iff S/v0=0
        I=(0,1); pw=lambda v,n:fpow(v,n,p); one=(1,0); ivals=[v for c,v in terms]+[I]
        m=1
        for v in ivals: m=lcm(m,order_el(v,one,pw,D))
        if m>MMAX: return (True,None)
        import random
        while True:
            g=(random.randrange(p),random.randrange(1,p))
            if all(fpow(g,D//q,p)!=(1,0) for q in primfac(D)): break
        h=fpow(g,D//m,p); logs={}; x=(1,0)
        for k in range(m): logs[x]=k; x=fmul(x,h,p)
    ei=logs[I]; coeffs={}
    for c,v in terms:
        k=logs[v]
        coeffs[k%m]=coeffs.get(k%m,0)+c[0]
        coeffs[(k+ei)%m]=coeffs.get((k+ei)%m,0)+c[1]
    return (True,reduce_cyc(coeffs,m))


def reps(N):
    out=[(x,y) for x in range(-int(N**.5)-1,int(N**.5)+2) for y in range(1,int(N**.5)+2) if x*x+y*y==N]
    keep=[]
    for z in out:
        if not any(assoc(z,k) or assoc(conj(z),k) for k in keep): keep.append(z)
    return keep
coefs=[(k,0) for k in range(-6,7) if k]+[(0,k) for k in (1,2,3)]+[(k,k) for k in (1,2,3)]+[(k,-k) for k in (1,2,3)]
pairs=[(R[i],R[j]) for N in range(2,400) for R in [reps(N)] for i in range(len(R)) for j in range(i+1,len(R)) if past_frontier(R[i],R[j])]
assert len(pairs)==11
seqs=[[(c1,z1),(c2,z2)] for z1,z2 in pairs for c1 in coefs for c2 in coefs]
def Dj(p): return p-1 if p%4==1 else p*p-1
def Dt(p): return p-1 if p%4==1 else p+1
def is_anchor(t,p,r): return all(gmul(c,gpow(z,r,p),p)[0]%p==0 for c,z in t)
def cyc_vec(coeffs,m):
    """reduce sum c x^e mod Phi_m, return coefficient vector (length phi(m))"""
    P=Phi(m); d=len(P)-1; a=[0]*m
    for e,c in coeffs.items(): a[e%m]+=c
    for k in range(m-1,d-1,-1):
        c=a[k]
        if c:
            for j in range(d+1): a[k-d+j]-=c*P[j]
    return a[:d]
def values(z1,z2,p,r):
    """exponents (in a common zeta_m) of w(z1)^r, w(conj z1)^r, w(z2)^r, w(conj z2)^r and of i; returns (m, logs)."""
    if p%4==1:
        D=p-1; I=next(x for x in range(2,p) if (x*x+1)%p==0); phi=lambda w:(w[0]+w[1]*I)%p
        vs=[pow(phi(z),r,p) for z in (z1,conj(z1),z2,conj(z2))]+[I]
        pw=lambda v,n:pow(v,n,p); one=1; mul=lambda a,b:a*b%p
        m=1
        for v in vs: m=lcm(m,order_el(v,one,pw,D))
        g=next(g for g in range(2,p) if all(pow(g,D//q,p)!=1 for q in primfac(D))); h=pow(g,D//m,p)
    else:
        D=p*p-1; vs=[fpow((z[0]%p,z[1]%p),r,p) for z in (z1,conj(z1),z2,conj(z2))]+[(0,1)]
        pw=lambda v,n:fpow(v,n,p); one=(1,0); mul=lambda a,b:fmul(a,b,p)
        m=1
        for v in vs: m=lcm(m,order_el(v,one,pw,D))
        g=next((a,b) for a in range(p) for b in range(1,p) if all(fpow((a,b),D//q,p)!=(1,0) for q in primfac(D))); h=fpow(g,D//m,p)
    logs={}; x=one
    for k in range(m): logs[x]=k; x=mul(x,h)
    return m,[logs[v] for v in vs]
def lattice(z1,z2,p,r):
    """integer kernel basis of x=(A1,B1,A2,B2) -> S(r), c_j = A_j + B_j i."""
    m,(e1,e1b,e2,e2b,ei)=values(z1,z2,p,r)
    # c v + conj(c) v' = A(v+v') + B i (v - v')
    ws=[{e1:1,e1b:1},{(e1+ei)%m:1,(e1b+ei)%m:-1},{e2:1,e2b:1},{(e2+ei)%m:1,(e2b+ei)%m:-1}]
    def add(d):
        out={}
        for e,c in d.items(): out[e%m]=out.get(e%m,0)+c
        return out
    cols=[cyc_vec(add(w),m) for w in ws]
    M=Matrix(cols).T
    ns=M.nullspace()
    return m,ns

def gperiod(z,M):
    w=(1,0); n=0
    while True:
        w=gmul(w,z,M); n+=1
        if w==(1,0): return n
def fam(z1,z2,p):
    D=Dj(p); M=D; H=M//2   # u mod M depends on c mod M/2
    L=lcm(M,lcm(gperiod(z1,M),gperiod(z2,M)))
    lat={}
    for r in range(D):
        m,ns=lattice(z1,z2,p,r)
        lat[r]=ns
    # sequences
    xs1=np.zeros(L,dtype=np.int64); ys1=np.zeros(L,dtype=np.int64); xs2=xs1.copy(); ys2=xs1.copy()
    w1=(1,0); w2=(1,0)
    for n in range(L):
        xs1[n],ys1[n]=w1; xs2[n],ys2[n]=w2; w1=gmul(w1,z1,M); w2=gmul(w2,z2,M)
    ns=np.arange(L)
    g=np.arange(H)
    A1,B1,A2,B2=np.meshgrid(g,g,g,g,indexing='ij')
    A1,B1,A2,B2=[a.reshape(-1,1) for a in (A1,B1,A2,B2)]
    res=[]
    U=(ns[None,:]+2*(A1*xs1[None,:]-B1*ys1[None,:])+2*(A2*xs2[None,:]-B2*ys2[None,:]))%M  # rows = residues
    Z=(U==0)
    out=[]
    for idx in range(Z.shape[0]):
        cls=sorted({int(n)%D for n in np.nonzero(Z[idx])[0]})
        rho=(int(A1[idx,0]),int(B1[idx,0]),int(A2[idx,0]),int(B2[idx,0]))
        if any(not lat[r] for r in cls): continue
        out.append((rho,tuple(cls)))
    return out,lat,L

def int_kernel(cols):
    """cols: list of 4 integer vectors (images of the 4 basis vectors). Return Z-basis of kernel (saturated), via unimodular row ops on [M^T | I]."""
    n=len(cols); rows=[list(cols[k])+[1 if j==k else 0 for j in range(n)] for k in range(n)]
    w=len(cols[0]); piv_row=0
    for col in range(w):
        # gcd-reduce column col among rows piv_row..n-1
        while True:
            nz=[k for k in range(piv_row,n) if rows[k][col]!=0]
            if len(nz)<=1: break
            k0=min(nz,key=lambda k:abs(rows[k][col]))
            for k in nz:
                if k!=k0:
                    q=rows[k][col]//rows[k0][col]; rows[k]=[a-q*b for a,b in zip(rows[k],rows[k0])]
        nz=[k for k in range(piv_row,n) if rows[k][col]!=0]
        if nz:
            k0=nz[0]; rows[piv_row],rows[k0]=rows[k0],rows[piv_row]; piv_row+=1
    return [r[w:] for r in rows[piv_row:]]
def lattice_Z(z1,z2,p,r):
    m,(e1,e1b,e2,e2b,ei)=values(z1,z2,p,r)
    ws=[{e1:1,e1b:1},{(e1+ei)%m:1,(e1b+ei)%m:-1},{e2:1,e2b:1},{(e2+ei)%m:1,(e2b+ei)%m:-1}]
    def add(d):
        out={}
        for e,c in d.items(): out[e%m]=out.get(e%m,0)+c
        return out
    cols=[cyc_vec(add(w),m) for w in ws]
    K=int_kernel(cols)
    for b in K: assert all(v==0 for v in cyc_vec(add({k:sum(b[j]*ws[j].get(k,0) for j in range(4)) for k in set().union(*ws)}),m))
    return K


T0=time.time()
FAMP=[(z1,z2,p) for z1,z2 in pairs for p in (7,17) if norm(z1)%p and norm(z2)%p]
# 1. Every class r mod D: exact lattice of coefficient vectors x=(A1,B1,A2,B2) with S(r)=0; rank-3 hyperplane families.
from math import gcd
from functools import reduce
def normal_of(K):
    nv=list(Matrix(K).nullspace()[0]); den=reduce(lambda a,b:a*b//gcd(a,b),[v.q for v in nv]); nv=[int(v*den) for v in nv]
    g=reduce(gcd,[abs(v) for v in nv]); nv=[v//g for v in nv]
    if next(v for v in nv if v)<0: nv=[-v for v in nv]
    return tuple(nv)
FAMS={}; LAT={}; CLS={}
for z1,z2,p in FAMP:
    D=Dj(p); H=D//2
    out,_,L=fam(z1,z2,p); CLS[(z1,z2,p)]={rho:c[0] for rho,c in out}
    assert all(len(c)==1 for rho,c in out)   # every coefficient residue has exactly one zero class mod D
    for r in range(D):
        K=lattice_Z(z1,z2,p,r); LAT[(z1,z2,p,r)]=K

        if len(K)==3:
            img=set(tuple(sum(c*b[j] for c,b in zip(coef,K))%H for j in range(4)) for coef in itertools.product(range(H),repeat=3))
            R=[x for x in img if CLS[(z1,z2,p)][x]==r]
            assert r%D!=0 and R
            FAMS.setdefault((z1,z2,p,normal_of(K)),[]).append((r,len(R),len(img)))
assert len(FAMS)==24
for k,v in FAMS.items():
    frac=sum(a for _,a,_ in v)/v[0][2]
    assert frac==(0.25 if k[2]==7 else 0.125)
print(f"1. {len(FAMP)} (root pair, prime) settings, exact coefficient lattice computed for every class; 24 rank-3 hyperplane families "
      f"(15 at p = 7 certifying 1/4 of their hyperplane mod 24, 9 at p = 17 certifying 1/8 mod 8). ok")

# 2. The worked example: z1=-12+i, z2=-9+8i, c1=A1+Bi, c2=A2+Bi, p=7, class 4 mod 48.
z1,z2=(-12,1),(-9,8)
CL=CLS[(z1,z2,7)]
for a1 in range(24):
    for b in range(24):
        for a2 in range(24):
            assert (CL[(a1,b,a2,b)]==4)==((a1+a2)%24==22)
assert gpow(z1,4,7)==(0,3) and gpow(z2,4,7)==(0,4)
K=LAT[(z1,z2,7,4)]; assert normal_of(K)==(0,1,0,-1) or normal_of(K)==(0,-1,0,1)
print("2. example: for c1=A1+Bi, c2=A2+Bi the only zero class mod 48 is 4 exactly when A1+A2 = 22 mod 24 (exhaustive); "
      "z1^4 = 3i, z2^4 = 4i mod 7, so S(4)=0 for every A1, A2, B. ok")

# 3. Random large members of every rank-3 family: no zero 1 <= n < 100 (exact), zeros mod D only in the family class, v_p(u(n)) = v_p(n) there.
random.seed(13); tests=0; mem=0
for (z1,z2,p,nv),v in FAMS.items():
    D=Dj(p); H=D//2
    for r,_,_ in v:
        K=LAT[(z1,z2,p,r)]
        got=0; tries=0
        while got<3 and tries<4000:
            tries+=1
            co=[random.randint(-10**5,10**5) for b in K]; x=[sum(c*b[j] for c,b in zip(co,K)) for j in range(4)]
            if CLS[(z1,z2,p)][tuple(a%H for a in x)]!=r: continue
            got+=1; mem+=1
            t=[((x[0],x[1]),z1),((x[2],x[3]),z2)]
            assert all(exact_u(n,t,1)!=0 for n in range(1,100))
            for n in range(0,3*D): 
                if u_mod(n,t,1,D)==0: assert n%D==r
            for _ in range(5):
                s=random.randrange(0,4); m2=p**(s+1); xx=(p**s*random.randrange(1,p))%m2
                n=r+D*(((xx-r)*pow(D,-1,m2))%m2)+D*m2*random.randrange(1,10**6)
                val=u_mod(n,t,1,p**6); vv=0
                while val%p==0 and vv<6: val//=p; vv+=1
                assert vv==s; tests+=1
        assert got==3
print(f"3. {mem} random members with coefficients up to about 10^5: no zero for 1 <= n < 100, zeros mod D only in the family class, {tests} valuation tests. ok")

# 4. Consistency with the finite PR #14 list: members of a certified class with a small zero have it only at n = 0 in class 0.
coefs=[(k,0) for k in range(-6,7) if k]+[(0,k) for k in (1,2,3)]+[(k,k) for k in (1,2,3)]+[(k,-k) for k in (1,2,3)]
def in_span(K,x):
    M=Matrix(K).T
    try: sol,params=M.gauss_jordan_solve(Matrix(x))
    except ValueError: return False
    # unique solution when K is a basis
    return all(v.is_integer for v in sol)
members=0; at0=0
for z1,z2,p in FAMP:
    D=Dj(p); H=D//2
    for c1 in coefs:
        for c2 in coefs:
            x=(c1[0],c1[1],c2[0],c2[1]); r=CLS[(z1,z2,p)][tuple(a%H for a in x)]
            if not in_span(LAT[(z1,z2,p,r)],x): continue
            members+=1; t=[(c1,z1),(c2,z2)]
            zs=[n for n in range(64) if exact_u(n,t,1)==0]
            if zs: assert zs==[0] and r==0; at0+=1
print(f"4. {members} sequences of the PR #14 list lie in a certified class; the {at0} with a small zero have it only at n = 0, in class 0, as the theorem allows. ok")
# 5. More primes (13, 29, 37; split, D = p-1 prime to every norm used): general search, where a residue may have several zero classes.
def zero_sets(z1,z2,p):
    D=Dj(p); M=D; H=M//2
    L=lcm(M,lcm(gperiod(z1,M),gperiod(z2,M)))
    xs1=np.zeros(L,dtype=np.int64); ys1=xs1.copy(); xs2=xs1.copy(); ys2=xs1.copy()
    w1=(1,0); w2=(1,0)
    for n in range(L):
        xs1[n],ys1[n]=w1; xs2[n],ys2[n]=w2; w1=gmul(w1,z1,M); w2=gmul(w2,z2,M)
    ns=np.arange(L)%D
    g=np.arange(H)
    B1,A2,B2=np.meshgrid(g,g,g,indexing='ij'); B1,A2,B2=[a.reshape(-1,1) for a in (B1,A2,B2)]
    base=(ns[None,:]+2*(-B1*ys1[None,:])+2*(A2*xs2[None,:]-B2*ys2[None,:]))%M
    res={}
    for a1 in range(H):
        U=(base+2*a1*xs1[None,:])%M
        Z=(U==0)
        for idx in range(Z.shape[0]):
            cls=frozenset(int(v) for v in ns[np.nonzero(Z[idx])[0]])
            res[(a1,int(B1[idx,0]),int(A2[idx,0]),int(B2[idx,0]))]=cls
    return res,L

MORE=[]
for p in (13,29,37):
    D=Dj(p); H=D//2; bad=set(fac(D))|{p}
    for z1,z2 in pairs:
        if any(norm(z1)%q==0 for q in bad): continue
        lat={r:lattice_Z(z1,z2,p,r) for r in range(D)}
        rk3=[r for r in range(D) if len(lat[r])==3]
        if not rk3: continue
        ZS,L=zero_sets(z1,z2,p)
        for r in rk3:
            K=lat[r]
            img=set(tuple(sum(c*b[j] for c,b in zip(coef,K))%H for j in range(4)) for coef in itertools.product(range(H),repeat=3))
            R=[x for x in img if ZS[x]==frozenset([r])]
            if R: MORE.append((z1,z2,p,r,normal_of(K),len(R)/len(img),K,ZS))
assert len(MORE)==14
for z1,z2,p,r,nv,frac,K,ZS in MORE:
    # reason: r = D/2, and z, conj(z) have opposite quadratic characters, so S(D/2) = 2 phi(i)(e1 B1 + e2 B2)
    assert r==Dj(p)//2
    I=[y for y in range(p) if y*y%p==p-1][0]; e=[]
    for (a,b) in (z1,z2):
        l1=pow((a+b*I)%p,(p-1)//2,p); l2=pow((a-b*I)%p,(p-1)//2,p)
        assert (l1*l2)%p==p-1; e.append(1 if l1==1 else -1)
    assert nv[0]==0 and nv[2]==0 and nv[1]!=0 and nv[3]==nv[1]*e[0]*e[1]
covered={(z1,z2) for z1,z2,p,nv in FAMS}|{(m[0],m[1]) for m in MORE}
assert covered==set(pairs)
random.seed(14); tests=0
for z1,z2,p,r,nv,frac,K,ZS in MORE:
    D=Dj(p); H=D//2; got=0; tries=0
    while got<3 and tries<20000:
        tries+=1
        co=[random.randint(-10**5,10**5) for b in K]; x=[sum(c*b[j] for c,b in zip(co,K)) for j in range(4)]
        if ZS[tuple(a%H for a in x)]!=frozenset([r]): continue
        got+=1; t=[((x[0],x[1]),z1),((x[2],x[3]),z2)]
        assert all(exact_u(n,t,1)!=0 for n in range(1,100))
        for n in range(3*D):
            if u_mod(n,t,1,D)==0: assert n%D==r
        for _ in range(5):
            s=random.randrange(0,4); m2=p**(s+1); xx=(p**s*random.randrange(1,p))%m2
            n=r+D*(((xx-r)*pow(D,-1,m2))%m2)+D*m2*random.randrange(1,10**6)
            val=u_mod(n,t,1,p**6); vv=0
            while val%p==0 and vv<6: val//=p; vv+=1
            assert vv==s; tests+=1
    assert got==3
print(f"5. p = 13, 29, 37: 14 more rank-3 families, all at r = D/2 with the hyperplane B1 + e1 e2 B2 = 0 that the quadratic characters predict; together with p = 7 and 17, every one of the 11 root pairs carries at least one; {tests} more valuation tests on random members. ok")
print(f"All checks passed. ({time.time()-T0:.0f} s)")
