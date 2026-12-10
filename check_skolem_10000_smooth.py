from math import gcd, isqrt, lcm
from functools import lru_cache

B=10_000
Q=(5,11,13,17,19,29,41,73,79,83,97,101,103,107,109,113)
X,Y=(-4,7),(8,1)

def mul(a,b,m):
    x,y=a; z,w=b
    return (x*z-y*w)%m,(x*w+y*z)%m

def zp(a,n,m):
    r=(1,0)
    while n:
        if n&1:r=mul(r,a,m)
        a=mul(a,a,m);n>>=1
    return r

def V(n,m):
    return (zp(X,n,m)[0]+2*zp(Y,n,m)[0])%m

def crt(r,L,s,M):
    d=gcd(L,M)
    if (s-r)%d:return None
    k=((s-r)//d)*pow(L//d,-1,M//d)%(M//d)
    return r+k*L,lcm(L,M)

def roots(q):
    P=(q-1) if q%4==1 else (q*q-1)
    t=lcm(1008,P,q)
    S=[]
    A,B=zp(X,P,q),zp(Y,P,q)
    for k in range(P):
        a,b=A[0],B[0]
        h=crt(228,1008,k,P)
        if h is not None:
            j=crt(*h,-4*a-8*b,q)
            if j is not None:S.append(j[0])
        A=mul(A,X,q);B=mul(B,Y,q)
    return t,set(S)

assert all(zp(z,1008,m)==(1,0) for z in (X,Y) for m in (7,9,16))
assert [n for n in range(1008) if all((4*V(n,m)+n)%m==0 for m in (7,9,16))]==[228]
F={q:roots(q) for q in Q}
assert all(all(r%q!=0 for r in F[q][1]) for q in (5,13))
@lru_cache(None)
def projection(q,d):return {x%d for x in F[q][1]}

def special(p,n):
    k=pow(pow(65,-1,p),n//2,p)
    a,b=(x*k%p for x in zp(X,n,p))
    c,d=(x*k%p for x in zp(Y,n,p))
    return (a==0 and c==0) or (b==0 and a in (1,p-1) and (a+2*c)%p==0)

def prime_branches(p):
    assert p not in (5,7,13)
    P=2*(p-(1 if p%4==1 else -1))
    d=gcd(P,1008)
    r0=228%d
    A,B=zp(X,r0,p),zp(Y,r0,p)
    C,D=zp(X,d,p),zp(Y,d,p)
    for s in range(r0,P,d):
        if (A[0]+2*B[0])%p==0:
            r,L=crt(*crt(228,1008,s,P),0,p)
            if all(r%g in projection(q,g) for q,(T,S) in F.items() if (g:=gcd(L,T))):
                if not special(p,r):
                    Rp,Lp=r,L
                    for a in range(1,4):
                        v=V(Rp,p**(a+1))
                        if v: 
                            assert v%p**a==0
                            yield (r,L,a)
                            break
                        Rp,Lp=crt(Rp,Lp,0,p**(a+1))
                    else:raise AssertionError((p,r,L))
        A=mul(A,C,p);B=mul(B,D,p)

primes=[p for p in range(11,B,2) if p!=13 and all(p%d for d in range(3,isqrt(p)+1,2))]
allowed={}
for p in primes:
    A=list(prime_branches(p))
    if A:
        exponents={a for _,_,a in A}
        assert len(exponents)==1
        allowed[p]=exponents.pop()
assert len(allowed)==44
assert allowed[331]==2 and all(e==1 for p,e in allowed.items() if p!=331)
print('Allowed factors:',allowed,flush=True)

r,L=228,1008
for q in (5,13,17,29,73,113):
    T,S=F[q]
    assert len(S)==1
    r,L=crt(r,L,next(iter(S)),T)
assert (r,L)==(160201235604,266453918640)

q=17
for e in range(2,8):
    m=q**e
    assert L%q**(e-1)==0 and L%m!=0
    assert zp(X,L,m)==zp(Y,L,m)==(1,0)
    assert r%12==L%12==0
    u=(4*V(r,m)+r)%m
    k=(-u//q**(e-1))*pow(L//q**(e-1),-1,q)%q
    assert u%q**(e-1)==0
    r+=k*L
    L*=q
    assert (4*V(r,m)+r)%m==0
assert r<L
assert r%12==L%12==0
r//=12;L//=12
assert gcd(r,L)==1
assert all(gcd(p,L)==1 for p in allowed)
print('m modulo',L,':',r,flush=True)

factors=[p**e for p,e in allowed.items()]
def products(A):
    out=[1]
    for a in A:
        out += [a*x%L for x in out]
    return out

mid=len(factors)//2
left=set(products(factors[:mid]))
right=[pow(a,-1,L) for a in factors[mid:]]
hits=sum((r*x%L) in left for x in products(right))
assert hits==0
print('PASS: no 10000-smooth zero index.')

