"""Checker for the inert-anchor criterion (Skolem-Inert-Anchor-Family-2026-12-13.md).
Run: python3 -I check_skolem_inert_anchor_family.py   (pure Python, about 3-5 minutes)
"""
import random, time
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

def certify(terms, pmax=120, n0=64):
    """Return ('zero',n) | ('cert',p,M,A,classes) | None. Coefficients must satisfy conj(c)/c in {1,-1,i,-i}."""
    for c,z in terms: assert c[0]==0 or c[1]==0 or abs(c[0])==abs(c[1])
    for n in range(n0):
        if exact_u(n,terms,1)==0: return ('zero',n)
    for p in range(3,pmax):
        if not(is_prime(p) and p%4==3): continue
        if any(norm(c)%p==0 or norm(z)%p==0 for c,z in terms): continue
        A=anchors(terms,p)
        if not A: continue
        M=closure(p+1); Z,L=zero_classes(terms,1,M,n0)
        cls=sorted({x%(p+1) for x in Z})
        assert Z, "zero-free by a congruence alone would contradict Prop 53"
        if all(x in A for x in cls): return ('cert',p,M,A,cls)
    return None

# 1. Eq 13 (main): u = n + 4Re(X^n) + 8Re(Y^n), X=-4+7i, Y=8+i.
eq13=[((2,0),(-4,7)),((4,0),(8,1))]
r=certify(eq13); assert r[0]=='cert', r
assert anchors(eq13,23)==[12]
M=closure(24); Z,L=zero_classes(eq13,1,M,64); assert sorted({x%24 for x in Z})==[12]
print("1. Eq 13: zeros mod 24 only in class 12, which is the p=23 anchor class (the proof on main). ok")
# 2. PR #6 family u_t = n + 4Re(X^n) + 8Re(Y^n), a=3+276t: the p=23 anchor certifies each member.
#    Side remark: for t=1 and t=3 some place above 5 has only 2 dominant roots (known decidable); t=0,2,4,5 are past the frontier.
front=[]
for t in range(6):
    a=3+276*t; X=(2-2*a,a+4); Y=(2*a+2,4-a); pr6=[((2,0),X),((4,0),Y)]
    assert 12 in anchors(pr6,23)
    Z,L=zero_classes(pr6,1,closure(24),64); assert sorted({x%24 for x in Z})==[12]
    front.append(past_frontier(X,Y))
assert front==[True,False,True,False,True,True]
print("2. PR #6 members t=0..5: p=23 anchor certifies each; t=1,3 sit inside the known-decidable region. ok")
# 3. QNR corollary: real c_j and N(z_j) a nonresidue mod p  =>  (p+1)/2 is an anchor class.
qn=0
for p in [q for q in range(3,200) if is_prime(q) and q%4==3]:
    for N in (65,85,145,205):
        if N%p and pow(N,(p-1)//2,p)==p-1:
            for z1,z2 in [((-8,1),(-7,4)),((-9,2),(-7,6)),((-12,1),(-9,8)),((-14,3),(-13,6))]:
                if norm(z1)==N:
                    for c1 in (1,-2,3):
                        for c2 in (2,-1,5):
                            if c1%p and c2%p:
                                assert (p+1)//2 in anchors([((c1,0),z1),((c2,0),z2)],p); qn+=1
print(f"3. QNR corollary: (p+1)/2 is an anchor class in all {qn} test cases. ok")
# 4. Family search past the decidability frontier.
def reps(N):
    out=[(x,y) for x in range(-int(N**.5)-1,int(N**.5)+2) for y in range(1,int(N**.5)+2) if x*x+y*y==N]
    keep=[]
    for z in out:
        if not any(assoc(z,k) or assoc(conj(z),k) for k in keep): keep.append(z)
    return keep
coefs=[(k,0) for k in range(-6,7) if k]+[(0,k) for k in (1,2,3)]+[(k,k) for k in (1,2,3)]+[(k,-k) for k in (1,2,3)]
pairs=[(R[i],R[j]) for N in range(2,400) for R in [reps(N)] for i in range(len(R)) for j in range(i+1,len(R)) if past_frontier(R[i],R[j])]
assert len(pairs)==11
stats={'cert':0,'zero':0,'open':0}; certs=[]
for z1,z2 in pairs:
    for c1 in coefs:
        for c2 in coefs:
            t=[(c1,z1),(c2,z2)]; r=certify(t)
            if r is None: stats['open']+=1
            else:
                stats[r[0]]+=1
                if r[0]=='cert': certs.append((t,r[1]))
assert stats=={'cert':1202,'zero':366,'open':3283}, stats
cx=sum(1 for t,p in certs if t[0][0][1] or t[1][0][1])
print(f"4. {len(pairs)} root pairs past the frontier, {len(pairs)*len(coefs)**2} sequences: {stats['cert']} certified zero-free "
      f"({cx} with a non-real coefficient), {stats['zero']} have a small zero, {stats['open']} not settled with p<120. ok")
# 5. Try to break it.
random.seed(1)
for t,p in certs:
    ws=[(1,0)]*len(t)
    for n in range(201):
        assert n+sum(2*(c[0]*w[0]-c[1]*w[1]) for (c,z),w in zip(t,ws))!=0
        ws=[(w[0]*z[0]-w[1]*z[1], w[0]*z[1]+w[1]*z[0]) for (c,z),w in zip(t,ws)]
tests=0
for t,p in random.sample(certs,200):
    A=anchors(t,p)
    for _ in range(40):
        r=random.choice(A); s=random.randrange(0,6); u=random.randrange(1,p)
        m1,m2=p+1,p**(s+1); x=(p**s*u)%m2
        n=r+m1*(((x-r)*pow(m1,-1,m2))%m2)+m1*m2*random.randrange(1,10**6)
        val=u_mod(n,t,1,p**8); v=0
        while val%p==0 and v<8: val//=p; v+=1
        assert v==s; tests+=1
for t,p in random.sample(certs,100):
    A=anchors(t,p); Z,L=zero_classes(t,1,closure(p+1),300); assert all(x%(p+1) in A for x in Z)
print(f"5. break attempts: no zero n<=200 in any certified case; v_p(u(n))=v_p(n) in {tests} random anchor-class tests; zero classes stable from n0=300. ok")
# 6. The coefficient hypothesis is needed: with c=4+i (conj(c)/c not a root of unity) the identity fails.
bad=tot=0
for p in [q for q in range(3,300) if is_prime(q) and q%4==3 and (65*17)%q]:
    for r in anchors([((4,1),(-4,7))],p):
        for s in (1,2,3):
            m1,m2=p+1,p**(s+1); x=p**s%m2
            n=r+m1*(((x-r)*pow(m1,-1,m2))%m2)+m1*m2*random.randrange(1,10**5)
            val=u_mod(n,[((4,1),(-4,7))],1,p**6); v=0
            while val%p==0 and v<6: val//=p; v+=1
            tot+=1; bad+=(v!=s)
assert bad>0
print(f"6. with coefficient 4+i (the hard preset's) the identity fails in {bad}/{tot} tests, so the hypothesis matters. ok")
print(f"All checks passed. ({time.time()-T0:.0f} s)")
