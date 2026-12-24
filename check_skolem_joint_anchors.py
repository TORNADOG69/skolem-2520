"""Checker for Skolem-Joint-Anchors-2026-12-13.md (extends PRs #14, #16, #17).
Run: python3 -I check_skolem_joint_anchors.py [300|10000|union]
Default 300 (about 30 s). 10000: both kinds below 10,000 (about 4 min). union: joint below 10,000 plus per-term below 100,000, the headline (about 9 min).
"""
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

ARG=sys.argv[1] if len(sys.argv)>1 else '300'
if ARG=='union': PMAX,PTERM=10000,100000   # joint anchors below 10,000 plus PR #17's per-term anchors below 100,000
else: PMAX=PTERM=int(ARG)
EXPECT={(300,300):2048,(10000,10000):2215,(10000,100000):2278}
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
def certify(t,pmax,pterm=None):
    """None if a zero n<64; else (p,'term'|'joint') for the first prime < pmax giving a per-term (PRs #14/#17) or joint anchor, or (None,None)."""
    if any(exact_u(n,t,1)==0 for n in range(64)): return None
    Pf=Prof(t); S=Pf.twoset(48); assert len(S)==1
    r2=next(iter(S)); b2=(r2,r2)
    pterm=pterm or pmax
    for p in range(3,max(pmax,pterm)):
        if SPF[p]!=p or any(norm(c)%p==0 or norm(z)%p==0 for c,z in t): continue
        r=Pf.zhat_mod(Dt(p),b2)
        if r is not None and is_anchor(t,p,r): return (p,'term')
        if p>=pmax: continue
        r=Pf.zhat_mod(Dj(p),b2)
        if r is None: continue
        mz,exn=joint_exact(t,p,r)
        if exn: return (p,'joint')
    return (None,None)

# 1. Counts.
cert=[]; zero=0; kind={'term':0,'joint':0}
for t in seqs:
    c=certify(t,PMAX,PTERM)
    if c is None: zero+=1; continue
    if c[0] is not None: cert.append((t,c[0],c[1])); kind[c[1]]+=1
assert zero==366
if (PMAX,PTERM) in EXPECT: assert len(cert)==EXPECT[(PMAX,PTERM)], len(cert)
print(f"1. joint anchors below {PMAX}, per-term anchors below {PTERM}: {len(cert)} of 4,485 certified zero-free ({kind['term']} by a per-term anchor, {kind['joint']} only by a joint anchor), {4485-len(cert)} still open. ok")
joint=[(t,p) for t,p,k in cert if k=='joint']

# 2. Brute force at small primes: every eventual zero class mod D is a class where S vanishes exactly.
nb=0
for t,p in joint:
    if p not in (5,7,11,13,17): continue
    D=Dj(p); Z,L=zero_classes(t,1,closure(D),64)
    cls={x%D for x in Z}
    assert cls and all(joint_exact(t,p,r)==(True,True) for r in cls); nb+=1
print(f"2. brute force over full periods at p = 5, 7, 11, 13, 17: all eventual zero classes are exact joint-anchor classes ({nb} certificates). ok")

# 3. Consistency: zhat = 0 mod p^4 at every joint anchor prime.
for t,p in joint:
    Pf=Prof(t); r2=next(iter(Pf.twoset(48)))
    assert Pf.nu(p,4,(r2,r2))==0
print(f"3. zhat = 0 mod p^4 at all {len(joint)} joint anchor primes. ok")

# 4. Exact: no zero n <= 200.
for t,p,k in cert:
    ws=[(1,0)]*2
    for n in range(201):
        assert n+sum(2*(cc[0]*w[0]-cc[1]*w[1]) for (cc,z),w in zip(t,ws))!=0
        ws=[(w[0]*z[0]-w[1]*z[1], w[0]*z[1]+w[1]*z[0]) for (cc,z),w in zip(t,ws)]
print("4. no zero n <= 200 in any certified case (exact). ok")

# 5. Random valuation tests v_p(u(n)) = v_p(n) on joint-anchor classes.
random.seed(11); tests=0
for t,p in random.sample(joint,min(150,len(joint))):
    Pf=Prof(t); r2=next(iter(Pf.twoset(48))); D=Dj(p); r=Pf.zhat_mod(D,(r2,r2))
    for _ in range(10):
        s=random.randrange(0,4); m1,m2=D,p**(s+1); x=(p**s*random.randrange(1,p))%m2
        n=r+m1*(((x-r)*pow(m1,-1,m2))%m2)+m1*m2*random.randrange(1,10**6)
        val=u_mod(n,t,1,p**6); v=0
        while val%p==0 and v<6: val//=p; v+=1
        assert v==s; tests+=1
print(f"5. v_p(u(n)) = v_p(n) in {tests} random joint-anchor tests. ok")

# 6. The exact test is not trivially true: on random classes it mostly fails, and S = 0 mod p alone is not enough.
random.seed(12); cnt={}
for _ in range(2000):
    t=random.choice(seqs); p=random.choice([5,7,11,13,17,19,23,29,31,37,41,43])
    if any(norm(c)%p==0 or norm(z)%p==0 for c,z in t): continue
    k=joint_exact(t,p,random.randrange(Dj(p))); cnt[k]=cnt.get(k,0)+1
assert cnt.get((True,False),0)>0 and cnt.get((False,False),0)>cnt.get((True,True),0)
print(f"6. random classes: {cnt.get((True,True),0)} exact zeros, {cnt.get((True,False),0)} zero mod p but not exact, {cnt.get((False,False),0)} nonzero mod p. ok")

# 7. The new hard preset (76, 499, 4134, ...) has no joint anchor below 3000, as PR #10 predicts.
t=[((4,1),(-4,7)),((34,0),(8,1))]
assert [exact_u(n,t,1) for n in range(4)]==[76,499,4134,37393]
Pf=Prof(t); S=Pf.twoset(48); assert len(S)==1; r2=next(iter(S)); modp=[]
for p in range(3,3000):
    if SPF[p]!=p or any(norm(c)%p==0 or norm(z)%p==0 for c,z in t): continue
    r=Pf.zhat_mod(Dj(p),(r2,r2))
    if r is None: continue
    mz,exn=joint_exact(t,p,r); assert not exn
    if mz: modp.append(p)
print(f"7. hard preset: no joint anchor at any prime below 3000 (S = 0 mod p only at {modp}, never exactly). ok")
print(f"All checks passed. ({time.time()-T0:.0f} s)")
