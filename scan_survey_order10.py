"""Scan for survey eq. (16): flags n in [start, stop) where |cos(n t1) + 2cos(n t2)| < 1e-6 (computed).
Usage: python3 -I scan_survey_order10.py start stop [chunk]. Needs numpy, mpmath. Writes flag_start_stop.txt.
Error budget for n < 10^11: computed g is within 1.1e-7 of the true value (see the note)."""
import numpy as np, mpmath, sys, time
mpmath.mp.dps=60
th1=mpmath.atan2(7,-4); th2=mpmath.atan2(1,8)
A1=int(mpmath.floor(th1/(2*mpmath.pi)*2**64)); A2=int(mpmath.floor(th2/(2*mpmath.pi)*2**64))
A1u=np.uint64(A1); A2u=np.uint64(A2)
start=int(sys.argv[1]); stop=int(sys.argv[2]); CH=int(sys.argv[3]) if len(sys.argv)>3 else 10**8; THR=1e-6
flag=[]; gmin=(9,None); T=time.time()
twopi=2*np.pi; sc=2.0**-53
for a in range(start,stop,CH):
    n=np.arange(a,min(a+CH,stop),dtype=np.uint64)
    f1=((n*A1u)>>np.uint64(11)).astype(np.float64)*sc
    f2=((n*A2u)>>np.uint64(11)).astype(np.float64)*sc
    g=np.abs(np.cos(twopi*f1)+2*np.cos(twopi*f2))
    i=int(np.argmin(g))
    if g[i]<gmin[0]: gmin=(float(g[i]),int(n[i]))
    idx=np.nonzero(g<THR)[0]
    flag+= [int(x) for x in n[idx]]
    del n,f1,f2,g
print('range',start,stop,'flagged',len(flag),'min',gmin,'time',round(time.time()-T))
open(f'flag_{start}_{stop}.txt','w').write('\n'.join(map(str,flag)))
