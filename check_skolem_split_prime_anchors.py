"""Checker for Skolem-Split-Prime-Anchors-2026-12-13.md (extends PRs #14 and #16).
Run: python3 -I check_skolem_split_prime_anchors.py [PMAX]
PMAX defaults to 10000 (a few minutes); 100000 reproduces the headline count.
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


PMAX=int(sys.argv[1]) if len(sys.argv)>1 else 10000
EXPECT={1000:1636,10000:1777,100000:1918}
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
def D(p): return p+1 if p%4==3 else p-1
def is_anchor(t,p,r): return all(gmul(c,gpow(z,r,p),p)[0]%p==0 for c,z in t)
def certify(t,pmax,kinds=(1,3)):
    """None if u has a zero n<64; else (p, kind) for the first anchor prime < pmax of the given kinds (p mod 4), or (None,None)."""
    if any(exact_u(n,t,1)==0 for n in range(64)): return None
    Pf=Prof(t); S=Pf.twoset(48); assert len(S)==1
    r2=next(iter(S)); b2=(r2,r2)
    for p in range(3,pmax):
        if SPF[p]!=p or p%4 not in kinds or any(norm(c)%p==0 or norm(z)%p==0 for c,z in t): continue
        r=Pf.zhat_mod(D(p),b2)
        if r is not None and is_anchor(t,p,r): return (p,p%4)
    return (None,None)

# 1. Split anchors by plain brute force, p < 120, case by case.
def anchors_split(t,p): return [r for r in range(p-1) if is_anchor(t,p,r)]
def brute_split(t):
    for p in range(5,120):
        if not(is_prime(p) and p%4==1) or any(norm(c)%p==0 or norm(z)%p==0 for c,z in t): continue
        A=anchors_split(t,p)
        if not A: continue
        Z,L=zero_classes(t,1,closure(p-1),64)
        if all(x%(p-1) in A for x in Z): return p
    return None
nsplit=0
for t in seqs:
    c=certify(t,120,kinds=(1,))
    if c is None: continue
    assert c[0]==brute_split(t),(t,c)
    nsplit+= c[0] is not None
print(f"1. split anchors p < 120: recursion agrees with brute force on all 4,485 zero-free-so-far sequences; {nsplit} certified by a split prime alone. ok")

# 2. Counts with both kinds of anchor prime.
cert=[]; zero=0; bykind={1:0,3:0}
for t in seqs:
    c=certify(t,PMAX)
    if c is None: zero+=1; continue
    if c[0] is not None: cert.append((t,c[0])); bykind[c[1]]+=1
assert zero==366
if PMAX in EXPECT: assert len(cert)==EXPECT[PMAX], len(cert)
print(f"2. anchor primes of both kinds below {PMAX}: {len(cert)} of 4,485 certified zero-free ({bykind[3]} first certified at an inert prime, {bykind[1]} at a split prime), {4485-len(cert)} still open. ok")

# 3. Consistency: the anchor forces the p-adic part of the profinite zero to be 0.
for t,p in cert:
    Pf=Prof(t); r2=next(iter(Pf.twoset(48)))
    assert Pf.nu(p,3,(r2,r2))==0
print(f"3. every certificate has zhat = 0 mod p^3 at its anchor prime. ok")

# 4. Exact: no zero n <= 200 in any certified case.
for t,p in cert:
    ws=[(1,0)]*2
    for n in range(201):
        assert n+sum(2*(cc[0]*w[0]-cc[1]*w[1]) for (cc,z),w in zip(t,ws))!=0
        ws=[(w[0]*z[0]-w[1]*z[1], w[0]*z[1]+w[1]*z[0]) for (cc,z),w in zip(t,ws)]
print("4. no zero n <= 200 in any certified case (exact). ok")

# 5. The key lemma at split anchors, to precision p^12: with phi: Z[i] -> Z_p,
#    gamma*w(alpha)^r + delta*w(beta)^r = 0 exactly (w = Teichmuller lift).
def sqrtm1(p,k):
    x=next(x for x in range(2,p) if (x*x+1)%p==0); M=p
    for _ in range(k):  # Hensel
        M=min(M*M,p**k); x=(x-(x*x+1)*pow(2*x,-1,M))%M
    return x%p**k
def teich(a,p,k):
    M=p**k; x=a%M
    for _ in range(k): x=pow(x,p,M)
    return x
split_cert=[(t,p) for t,p in cert if p%4==1]
for t,p in split_cert:
    k=12; M=p**k; I=sqrtm1(p,k); Pf=Prof(t); r2=next(iter(Pf.twoset(48))); r=Pf.zhat_mod(p-1,(r2,r2))
    for c,z in t:
        phi=lambda w:(w[0]+w[1]*I)%M
        g,d=phi(c),phi(conj(c)); al,be=phi(z),phi(conj(z))
        assert (g*teich(al,p,k)**r+d*teich(be,p,k)**r)%M==0
print(f"5. exact cancellation gamma*w(alpha)^r + delta*w(beta)^r = 0 holds mod p^12 at all {len(split_cert)} split certificates. ok")

# 6. Random valuation tests at split certificates, including n with high p-valuation.
random.seed(7); tests=0
for t,p in random.sample(split_cert,min(150,len(split_cert))):
    Pf=Prof(t); r2=next(iter(Pf.twoset(48))); r=Pf.zhat_mod(p-1,(r2,r2))
    for _ in range(10):
        s=random.randrange(0,4); m1,m2=p-1,p**(s+1); x=(p**s*random.randrange(1,p))%m2
        n=r+m1*(((x-r)*pow(m1,-1,m2))%m2)+m1*m2*random.randrange(1,10**6)
        val=u_mod(n,t,1,p**6); v=0
        while val%p==0 and v<6: val//=p; v+=1
        assert v==s; tests+=1
print(f"6. v_p(u(n)) = v_p(n) in {tests} random split-anchor tests. ok")
# 7. Independent brute force at larger split primes: the zero class mod p-1 from a full period equals zhat and is an anchor class.
for p,t,want in [(1601,[((0,1),(-17,4)),((3,-3),(-16,7))],950),(6529,[((3,0),(-18,1)),((3,3),(-17,6))],5508),(7057,[((3,-3),(-16,3)),((-6,0),(-12,11))],4410)]:
    Z,L=zero_classes(t,1,closure(p-1),64); cls=sorted({x%(p-1) for x in Z})
    Pf=Prof(t); r2=next(iter(Pf.twoset(48)))
    assert cls==[want]==[Pf.zhat_mod(p-1,(r2,r2))] and is_anchor(t,p,want)
print("7. split primes 1601, 6529, 7057: brute force over full periods gives the same single class as zhat, an anchor class. ok")
print(f"All checks passed. ({time.time()-T0:.0f} s)")
