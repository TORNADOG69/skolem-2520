# Edge test for the write-up Main Theorem: (-18+i, -17+6i), e = 2, primes with m > 1 and s > e+2, negative a.
# python3 -I check_skolem_writeup_edge.py   (needs sympy, about 1 min)
import random
from sympy import isprime, sqrt_mod
def gmul(a,b,M=None):
    r=(a[0]*b[0]-a[1]*b[1], a[0]*b[1]+a[1]*b[0])
    return (r[0]%M,r[1]%M) if M else r
def gpow(a,n,M):
    r=(1,0); b=(a[0]%M,a[1]%M)
    while n:
        if n&1: r=gmul(r,b,M)
        b=gmul(b,b,M); n>>=1
    return r
def u_mod(a,cs,zs,n,M):
    s=a*n
    for c,z in zip(cs,zs):
        w=gmul(c,gpow(z,n,M),M); s+=2*w[0]
    return s%M
def u_exact(a,cs,zs,n):
    s=a*n
    for c,z in zip(cs,zs):
        w=(c[0],c[1]); zz=(1,0)
        for _ in range(n): zz=gmul(zz,z)
        w=gmul(c,zz); s+=2*w[0]
    return s
def v2(x):
    k=0
    while x%2==0: x//=2;k+=1
    return k
z1,z2=(-18,1),(-17,6)
e=2
rng=random.Random(5)
found=[]
for p in range(17,20000):
    if not isprime(p) or (p-1)%2**(e+2): continue
    if 325%p==0: continue
    I=sqrt_mod(-1,p)
    phi=lambda z:(z[0]+z[1]*I)%p
    psi=lambda z:pow(phi(z),(p-1)//2**e,p)
    a1,a1b,a2,a2b=psi(z1),psi((z1[0],-z1[1])),psi(z2),psi((z2[0],-z2[1]))
    if a1==a1b and a2==a2b and (a1+a2)%p==0:
        found.append(p)
print("A-type primes at e=2:",found[:20])
bad=0;tested=0
for p in found[:12]:
    D=p-1; s=v2(D); m=D>>s; t=s-e+1
    for trial in range(4):
        A=2**(t-3)*(2*rng.randrange(-50,50)+1)
        B1,B2=rng.randrange(-10**6,10**6),rng.randrange(-10**6,10**6)
        a=rng.choice([-1,1])*rng.choice([x for x in range(1,200,2) if x%p and __import__('math').gcd(x,m)==1])
        cs=[(m*A,m*B1),(m*A,m*B2)]
        zs=[z1,z2]
        for n in range(0,250):
            if u_exact(a,cs,zs,n)==0: bad+=1; print("ZERO",p,n)
        # valuation test on the allowed classes
        for _ in range(30):
            k=rng.randrange(1,2**e,2)
            r=m*2**(t-1)*k % D
            j=rng.randrange(0,4)
            n=r+D*rng.randrange(1,10**6)*p**j
            vn=0;x=n
            while x%p==0:x//=p;vn+=1
            M=p**(vn+2)
            val=u_mod(a,cs,zs,n,M)
            vu=0;y=val
            while y%p==0 and vu<vn+2: y//=p;vu+=1
            tested+=1
            if vu!=vn: bad+=1; print("VAL",p,n,vn,vu)
        # pinning: any n with u(n)=0 mod 2^t*m must be in an allowed class mod 2^t*m? check mod 2^t*m*... exhaustive over n mod 2^(t+1)*m period
print("edge tests: bad",bad,"valuation tests",tested)
