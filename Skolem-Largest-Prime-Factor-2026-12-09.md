# Any zero index has a prime factor greater than 500

2026-12-09. For the sequence in the README, write V(n)=Re((-4+7i)^n)+2Re((8+i)^n), so u(n)=4V(n)+n. We prove that every nonnegative zero index has a prime factor above 500. This rules out arbitrarily large indices built only from primes at most 500. It is not a larger finite search or a proof that the sequence never hits zero.

## Modular certificate

The [previous note](Skolem-Prime-Factor-Restriction-2026-12-08.md) gives n=228 mod 1008, hence n=12m with m=7 mod 12 and m=5 mod 7. For an odd prime p, if p^e divides n at a zero then V(n)=0 mod p^e. For either Gaussian base z, directly verify z^e=z^(e+P) mod p^e with P=(p^2-1)p^(e-1). This makes P a period for all exponents n>=e; the check also covers primes dividing the norm 65 without assuming z is a unit.

For each p, enumerate n=228 mod 1008 with p^e | n in a full period L=lcm(1008,p^e,P), retaining only V(n)=0 mod p^e. For each extra prime q, find all roots of u(n)=0 mod q with n=228 mod 1008, in a full period T=lcm(1008,q(q^2-1)). Keep a candidate only if its class mod gcd(L,T) matches at least one of those roots. This is necessary by the Chinese remainder theorem. We do not assume pairwise compatibility is sufficient for a zero. All candidate indices are at least 228.

Using q in (5,11,13,17,19,29,41,73,79,83), the only possible prime divisors from 5 through 500 are 23, 157 and 331. The same check excludes 157^2 and forces n=1 mod 11 if 331 divides n.

If n had no prime factor above 500, it would equal 12*23^a*157^b*331^c, with b=0 or 1. The condition m=7 mod 12 forces a even and c odd, so 331 divides n. Modulo 7 the powers of 2 are 1, 2, 4, whereas m=5 and m=2^(a+c)*3^b. Thus b=1. But then n=3 mod 11 because 12, 23 and 331 are 1 mod 11 and 157 is 3. This contradicts n=1 mod 11.

## Reproduce (Python 3.9+, standard library)

```python
from math import gcd, isqrt, lcm

Q = (5,11,13,17,19,29,41,73,79,83)
X, Y = (-4,7), (8,1)

def mul(x,y,m):
    a,b=x; c,d=y
    return (a*c-b*d)%m, (a*d+b*c)%m

def power(z,n,m):
    r=(1,0)
    while n:
        if n&1: r=mul(r,z,m)
        z=mul(z,z,m); n//=2
    return r

def sweep(start,step,L,m,condition):
    A,B=(power(z,start,m) for z in (X,Y))
    C,D=(power(z,step,m) for z in (X,Y))
    out=[]
    for n in range(start,start+L,step):
        if condition(n,A[0]+2*B[0]): out.append(n%L)
        A=mul(A,C,m); B=mul(B,D,m)
    return out

def period(p,e):
    m=p**e; P=(p*p-1)*p**(e-1)
    for z in (X,Y):
        assert power(z,e,m)==power(z,e+P,m)
    return m,P

filters=[]
for q in Q:
    m,P=period(q,1)
    T=lcm(1008,q,P)
    roots=sweep(228,1008,T,q,lambda n,v:(4*v+n)%q==0)
    filters.append((T,roots))

def candidates(p,e=1):
    m,P=period(p,e)
    if gcd(1008,m)!=1:
        assert p==7 and 228%7!=0
        return []
    start=m*((228*pow(m,-1,1008))%1008)
    L=lcm(1008,m,P)
    R=sweep(start,lcm(1008,m),L,m,lambda n,v:v%m==0)
    for T,S in filters:
        d=gcd(L,T)
        projected={s%d for s in S}
        R=[r for r in R if r%d in projected]
    return sorted(R)

primes=[p for p in range(5,501,2)
        if all(p%d for d in range(2,isqrt(p)+1))]
survivors={p:r for p in primes if (r:=candidates(p))}
assert survivors=={
    23:[243156],
    157:[25605444,27662772,70866660,72923988,130529172],
    331:[764439204],
}
assert not candidates(157,2)
assert 764439204%11==1
print('PASS')
```

The residue lists were also reproduced using integer traces and their doubling identities, checking compatible residues directly instead of projecting each filter. AI assistance was used in deriving and checking this note. The v1.0 finite certificate and archived DOI are unchanged.
