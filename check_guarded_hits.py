"""Outward-rounded integer intervals for indices in the first column, from #31."""
from math import factorial
import sys
Q=1<<224
H=Q//2
R=Q//4
ceil=lambda x,y: -((-x)//y)
def atan(a,b):
    lo=hi=0
    for j in range(192):
        e=2*j+1; x,y=Q*a**e,b**e*e
        if j%2: lo-=ceil(x,y); hi-=x//y
        else: lo+=x//y; hi+=ceil(x,y)
    assert Q*a**385<b**385*385
    return lo,hi+1
p,q=atan(1,5); r,s=atan(1,239)
pl,ph=16*p-4*s,16*q-4*r
assert 3*Q<pl<=ph and 2*ph<7*Q
def turn(a,b,k):
    lo,hi=atan(a,b); lo=k+Q*lo//(2*ph); hi=k+ceil(Q*hi,2*pl)
    return (lo+hi)//2,(hi-lo+1)//2
A,eA=turn(4,7,R); B,eB=turn(1,8,0)
C=[(((-1)**j*Q)//factorial(2*j),ceil((-1)**j*Q,factorial(2*j))) for j in range(33)]
assert Q*5**33<2**33*factorial(66)
for center,error,original in ((A,eA,113186310095528654019511308053859183414),
                              (B,eB,6734770632096352179287626750042712426)):
    assert 2*(abs(center-(original<<96))+error)<1<<96
def icos(t):
    k=t%Q; sign=k>=H; v=k%H
    if v>R: v=H-v; sign=not sign
    x0=2*v*pl//Q; x1=ceil(2*v*ph,Q)
    y0=x0*x0//Q; y1=ceil(x1*x1,Q)
    assert 2*y1<=5*Q
    lo,hi=C[32]
    for c,d in reversed(C[:32]):
        lo=c+lo*(y1 if lo<0 else y0)//Q
        hi=d+ceil(hi*(y0 if hi<0 else y1),Q)
    return (-hi-1,-lo+1) if sign else (lo-1,hi+1)
def cert(n):
    assert 400<=n<9*10**18
    lo,hi=icos(n*A); z,w=icos(n*B)
    E=7*n*(eA+2*eB)
    lo,hi=lo+2*z-E,hi+2*w+E
    lower=max(lo,-hi)
    assert lower>Q>>100
    return lower
def times(a,b): return (a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])
x=y=(1,0)
for n in range(400):
    assert (2*x[0]+4*y[0])**2>2**n
    x,y=times(x,(-4,7)),times(y,(8,1))
for name in sys.argv[1:]:
    nlist=[int(x.split()[0]) for x in open(name) if x.strip()]
    assert len(set(nlist))==len(nlist)
    lo,n=min((cert(n),n) for n in nlist if n>=400)
    print(f"{name}: {len(nlist)} distinct listed indices; min certified |g| >= {lo/Q:.16g} at {n}")
