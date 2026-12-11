from hashlib import sha256
from math import lcm
def mul(a,b,m):
 x,y=a; z,w=b
 return (x*z-y*w)%m,(x*w+y*z)%m
def pw(a,n,m):
 r=(1,0)
 while n:
  if n&1:r=mul(r,a,m)
  a=mul(a,a,m)
  n//=2
 return r
def u(n,m):
 a,b=pw((-4,7),n,m)
 c,_=pw((8,1),n,m)
 return (8*a-2*b+68*c+n)%m
assert [u(n,10**12) for n in range(6)]==[76,499,4134,37393,228720,1799543]
assert [n for n in range(48) if u(n,48)==0]==[4]
assert pw((-4,7),48,17)==pw((8,1),48,17)==(1,0)
assert [n for n in range(16*17) if n%16==4 and u(n,17)==0]==[36]
assert all(u(n,17)!=0 for n in range(lcm(16,17)) if n%17==0)
assert u(580,23)==0 and 580%23!=0
assert u(1012,23)!=0 and 1012%23==0
# k=12 mod 17 makes u(4+48*k)=0 mod 17.
k,q=12,17
assert u(4+48*k,q)==0
for step in range(10):
    Q=q*q
    A=u(4+48*k,Q)
    B=(u(4+48*(k+q),Q)-A)%Q
    assert A%q==B%q==0 and (B//q)%17==48%17
    k+=q*((-(A//q)*pow(B//q,-1,q))%q)
    q=Q
    assert 0<=k<q and u(4+48*k,q)==0
r=4+48*k
assert 10**1200<r<48*q
q80=48*17**80
assert sha256(str(r%q80).encode()).hexdigest()=="fbc39f80295c4dad3b5fb1824f6f58509e17662511dcc562445b42caf1a10a8d"
print("Unique survivor mod 48*17^1024:",len(str(r)),"digits; first 24:",str(r)[:24])
print("SHA-256:",sha256(str(r).encode()).hexdigest())
print("Proved no zero through 10^1200.")
