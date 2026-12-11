"""Exact checks; the accompanying note proves the unbounded claims."""
from math import lcm

def mul(z,w,m=None):
    a,b=z; c,d=w
    ans=(a*c-b*d,a*d+b*c)
    return ans if m is None else tuple(x%m for x in ans)

def power(z,n,m):
    result=(1,0)
    while n:
        if n&1: result=mul(result,z,m)
        z=mul(z,z,m)
        n//=2
    return result

def pair(t):
    a=3+276*t
    return (2-2*a,a+4),(2*a+2,4-a)

def term(t,n,m):
    X,Y=pair(t)
    return (n+4*power(X,n,m)[0]+8*power(Y,n,m)[0])%m

def factors(n):
    d=2
    while d*d<=n:
        e=0
        while n%d==0: n//=d; e+=1
        if e: yield d,e
        d+=1 if d==2 else 2
    if n>1: yield n,1

def close(m):
    while True:
        old=m
        for p,_ in factors(old):
            if p>2: m=lcm(m,p*p-1)
        if m==old: return m

def zero(t,m):
    """Lift digits from the smallest prime up for a closed modulus."""
    assert close(m)==m
    ff=list(factors(m))
    threshold=max((e for _,e in ff),default=1)
    r,W=0,1
    for p,e in ff:
        for j in range(1,e+1):
            mod=p**j
            matches=[r+k*W for k in range(p)
                     if term(t,r+k*W+(threshold+1)*m,mod)==0]
            assert len(matches)==1,(t,m,p,j,matches)
            r=matches[0]; W*=p
    return r

def brute(t,m):
    X,Y=pair(t)
    threshold=max((e for _,e in factors(m)),default=1)
    x,y=power(X,threshold,m),power(Y,threshold,m)
    found=[]
    for n in range(threshold,threshold+m):
        if (n+4*x[0]+8*y[0])%m==0: found.append(n%m)
        x,y=mul(x,X,m),mul(y,Y,m)
    return found

for t in range(12):
    X,Y=pair(t)
    assert power(X,4,12)==power(Y,4,12)==(5,0)
    assert power(X,12,23)==power(Y,12,23)==(0,21)
    for s in range(21):
        for h in (1,5,7,25,29):
            n=12*23**s*h
            m=23**(s+1)
            r=term(t,n,m)
            assert r==n%m and r!=0
    for m in map(close,(2,3,5,7,11,2**6*5**2)):
        assert brute(t,m)==[zero(t,m)]
m0=2**40 * 3**30 * 5**20 * 7**15 * 11**10 * 13**8 * 17**7 * 23**6
m=close(m0)
for t in (0,1,11,100):
    r=zero(t,m)
    assert term(t,r+3*m,m)==term(t,r+4*m,m)==0
    for p,_ in factors(m):
        assert term(t,r+3*m+m//p,m)!=0
print(f"Passed: 12 family members, 72 exhaustive periods, and four constructions at a {m.bit_length()}-bit closed modulus.")

