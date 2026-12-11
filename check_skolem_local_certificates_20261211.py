"""Exact reproducibility checks for the local certificate follow-up."""

def mul(a,b,m):
    x,y=a
    z,w=b
    return ((x*z-y*w)%m,(x*w+y*z)%m)

def gp(z,n,m):
    out=(1,0)
    while n:
        if n&1:
            out=mul(out,z,m)
        z=mul(z,z,m)
        n//=2
    return out

def vp(x,p):
    assert x
    s=0
    while x%p==0:
        x//=p
        s+=1
    return s

def injectivity():
    X,Y=(-4,7),(8,1)
    assert gp(X,4,16)==gp(Y,4,16)==(1,0)
    a=b=(1,0)
    mod=2**14
    u=[]
    for n in range(4096):
        u.append((4*a[0]+8*b[0]+n)%mod)
        a,b=mul(a,X,mod),mul(b,Y,mod)
    for k in range(1,13):
        q=2**k
        assert len({z%q for z in u[:q]})==q
    tests=0
    for n in range(len(u)):
        for d in (1,2,3,4,5,8,16,31,64,128,512,1024):
            if n+d<len(u):
                assert vp(u[n+d]-u[n],2)==vp(d,2)
                tests+=1
    assert tests==47354
    print(f"2-adic injectivity: {tests} pair tests and permutations modulo 2^1..2^12")

def new_bases():
    X,Y=(10,5),(11,2)
    assert gp(X,4,12)==gp(Y,4,12)==(5,0)
    assert gp(X,12,23)==gp(Y,12,23)==(0,6)
    tests=0
    for t in range(1,400,2):
        if t%23==0:
            continue
        for s in range(5):
            m,n=23**(s+1),12*t*23**s
            assert gp(X,n,m)[0]==gp(Y,n,m)[0]==0
            assert vp(n,23)==s
            tests+=1
    assert tests==955
    print(f"Second norm family: {tests} residue checks")

def anchor():
    X,Y=(1,18),(10,15)
    assert sum(z*z for z in X)==sum(z*z for z in Y)==325
    assert X[0]%3==Y[0]%3==1 and X[1]%3==Y[1]%3==0
    assert X[1]-Y[1]==3
    tests=0
    for s in range(15):
        q=3**(s+2)
        for t in range(1,91):
            if t%3==0:
                continue
            m=t*3**s
            u=gp(X,m,q)[1]-gp(Y,m,q)[1]
            assert vp(u,3)==s+1
            tests+=1
    assert tests==900
    print(f"Backward anchor: {tests} exact residue checks")

def obstruction():
    k,q=0,1
    trace=[]
    for r in range(2,9):
        m=5**r
        candidates=[k+j*q for j in range(5) if
                    (8*pow(16,k+j*q,m)-3)%m==0]
        assert len(candidates)==1
        k=candidates[0]
        q*=5
        trace.append(k)
    assert trace==[1,1,26,151,2026,11401,11401]
    print(f"5-adic obstruction: unique lifts at tested levels: {trace}")

if __name__=="__main__":
    injectivity()
    new_bases()
    anchor()
    obstruction()
