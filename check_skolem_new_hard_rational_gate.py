"""Exact checks of the constants and cases, not a test for irrationality."""
from fractions import Fraction
from math import gcd

A=((-4,7),(-4,-7),(8,1),(8,-1))
C=((4,1),(4,-1),(34,0),(34,0))
L=(11,14,13,12)
ZERO=(0,0)
ONE=(1,0)

def mul(z,w):
    a,b=z; c,d=w
    return a*c-b*d,a*d+b*c

def gp(z,n):
    if n<0:
        a,b=z; D=a*a+b*b
        z=(Fraction(a,D),Fraction(-b,D)); n=-n
    q=ONE
    while n:
        if n&1: q=mul(q,z)
        n//=2; z=mul(z,z)
    return q

def add(x,y):
    return tuple(a+b for a,b in zip(x,y))

def twisted(r):
    """Coordinates in 1,zeta,zeta^2,zeta^3 over Q(i), zeta^4=-i."""
    coords=[(r,0),ZERO,ZERO,ZERO]
    for alpha,c,l in zip(A,C,L):
        q,j=divmod(l*(4-r),4)
        a=mul(mul(c,gp(alpha,r)),gp((0,-1),q%4))
        coords[j]=add(coords[j],a)
    return coords

def e(p,b):
    d=1
    while b%p==0: d*=p; b//=p
    return 1 if d==1 else (p-1)*d//p

assert len({pow(3,j,17) for j in range(16)})==16
assert pow(3,12,17)==4
assert [pow(3,j,17) for j in L]==[(a+4*b)%17 for a,b in A]
for a,b in A:
    assert a*a+b*b==65
for r in range(-63,128):
    v=twisted(r)
    if r%4:
        assert any(w!=ZERO for w in v[1:])
    elif r%8==0:
        a,b=v[0]
        assert gcd(a.denominator if isinstance(a,Fraction) else 1,2)==1
        assert gcd(b.denominator if isinstance(b,Fraction) else 1,2)==1
        assert (a.numerator%2,b.numerator%2)==(1,1)
    elif r%16==12:
        assert v[0][0]==r!=0 and v[1:]==[ZERO]*3
    else:
        expect=(r,0)
        for a,c in zip(A,C): expect=add(expect,mul(c,gp(a,r)))
        assert v==[expect,ZERO,ZERO,ZERO]
assert all(e(5,b)%b or e(13,b)%b for b in range(2,20001))
assert 2*5+68 < 65**6
print("Passed: residues, 191 exact twisted evaluations, and 19,999 ramification checks.")

