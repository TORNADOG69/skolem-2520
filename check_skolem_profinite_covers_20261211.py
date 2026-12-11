"""Exact finite cross-checks; the universal claims are in the companion note."""
from math import prod

def vp(n, p):
    assert n != 0
    s = 0
    while n % p == 0:
        s += 1
        n //= p
    return s

def q(x):
    return (x**3 - 19) * (x*x + x + 1)

def lucas_mod(n, m):
    a, b, c, d = 1, 0, 0, 1
    for bit in bin(n)[2:]:
        a, b, c, d = ((a*a+b*c)%m, (b*(a+d))%m,
                      (c*(a+d))%m, (c*b+d*d)%m)
        if bit == "1":
            a, b, c, d = (a+b)%m, a, (c+d)%m, c
    return (a+d)%m

def root(p, depth):
    if p == 3:
        f, fp, x, steps = lambda n:n**3-19, lambda n:3*n*n, 7, depth.bit_length()+2
        M = p**(depth+4)
        for _ in range(steps):
            assert f(x) % 3 == fp(x) % 3 == 0
            x = (x - (f(x)//3)*pow(fp(x)//3, -1, M)) % M
        assert f(x) % (p**depth) == 0
        return x
    f = (lambda n:n*n+n+1) if p % 3 == 1 else (lambda n:n**3-19)
    x = next(j for j in range(p) if f(j) % p == 0)
    m = p
    for _ in range(1, depth):
        x = next(x+m*j for j in range(p) if f(x+m*j) % (m*p) == 0)
        m *= p
    return x

def crt(residues, moduli):
    M = prod(moduli)
    return sum(x*(M//m)*pow(M//m,-1,m) for x,m in zip(residues,moduli)) % M

def main():
    assert [n for n in range(4) if vp(3*n+1+2**n,2)!=vp(3*n+1,2)] == [0,1]
    assert all(vp(3*n+1+2**n,2)==vp(3*n+1,2) for n in range(4,200))
    assert all(vp(1+(-1)**n+2**n,2)==n for n in range(1,200,2))
    x,y=2,1
    for n in range(100):
        assert q(n+3)*x > 0
        assert lucas_mod(n,100003)==x%100003
        x,y=y,x+y
    primes = (2,3,5,7,11,13,19,31)
    prev_roots, prev_moduli = [0]*len(primes), [1]*len(primes)
    for depth in (1,2,3,8,16,32):
        moduli = [p**depth for p in primes]
        roots = [root(p,depth) for p in primes]
        assert all(q(x)%m==0 for x,m in zip(roots,moduli))
        assert all(x % m == y % m for x,m,y in zip(roots,prev_moduli,prev_roots))
        prev_roots, prev_moduli = roots, moduli
        M = prod(moduli)
        for offset in (1, 7, 43):
            n = crt([x-3 for x in roots],moduli)+offset*M
            reversible = q(n+3)*lucas_mod(n,M) % M
            assert reversible == 0 and reversible*pow(2,n,M)%M==0
    # Non-diagonal Fitting projector for A=[[1,1],[0,2]], mod 2^k.
    def multiply(a,b,m):
        return tuple(sum(a[2*i+h]*b[2*h+j] for h in (0,1))%m
                     for i in (0,1) for j in (0,1))
    for k in range(1,17):
        m=2**k
        A=(1,1,0,2)
        P=(1,m-1,0,0)
        B=(1,0,0,1)
        for n in range(1,k+12):
            B=multiply(B,A,m)
            if n>=k:
                assert B==P
        assert multiply(P,P,m)==multiply(P,A,m)==multiply(A,P,m)==P
    print("PASS: prefix and zero branches, Lucas comparison, and CRT lifts through depth 32")

if __name__ == "__main__":
    main()
