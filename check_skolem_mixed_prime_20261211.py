"""Exact checks for the mixed-prime Skolem certificate."""
from fractions import Fraction

X=(11,19,31,59)
C=(37,-64,28,-1)

def exact(n):
    return sum(c*Fraction(x)**(n+2) for x,c in zip(X,C))

def val(k,p):
    assert k
    s=0
    while k%p==0:
        k//=p
        s+=1
    return s

def check():
    assert exact(-2)==exact(-1)==0
    assert tuple(exact(n) for n in range(4))==(4800,239040,5942400,-65819520)
    assert all(x*x%15==1 for x in X)
    assert val(int(exact(0)),3)==val(int(exact(1)),5)==1
    assert val(int(exact(0)),5)==val(int(exact(1)),3)==2
    for n in range(-500,2520):
        if n in (-2,-1):
            continue
        p,n0=(3,-2) if n%2==0 else (5,-1)
        s=val((n-n0)//2,p)
        q=p**(s+2)
        u=sum(c*pow(x,n+2,q) for x,c in zip(X,C))%q
        assert val(u,p)==s+1
    print("PASS: exact anchors, first differences, 2520 forward and 500 backward indices")

if __name__=="__main__":
    check()
