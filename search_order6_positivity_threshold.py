import mpmath, sys, time
import sys; sys.set_int_max_str_digits(0)
D=int(sys.argv[1]); r=mpmath.mpf(sys.argv[2])
mpmath.mp.dps=D
alpha=mpmath.atan2(4,3)/(2*mpmath.pi)
a=[]; x=alpha
p0,q0,p1,q1=1,0,0,1   # convergent of a0=0
x=1/alpha
res=None; k=0
lim=10**(D//2-100)
while q1<lim:
    ai=int(mpmath.floor(x)); x=1/(x-ai); k+=1
    p0,q0,p1,q1=p1,q1,ai*p1+p0,ai*q1+q0
    d=q1*alpha-p1
    if d>0:
        v=q1*mpmath.tan(mpmath.pi*d)
        if v<r: res=('A',k,ai,len(str(q1)),v); break
    else:
        v=q1*mpmath.tan(-mpmath.pi*d)
        if v<r: res=('B',k,ai,len(str(q1)),v); 
        if res and res[0]=='B': pass
print(res if res else ('none up to q digits',len(str(q1)),'terms',k))
