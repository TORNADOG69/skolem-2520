import sys, time, json, os
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from lib import *
hi,part,nparts,budget=int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3]),float(sys.argv[4])
fn=os.path.join(os.path.dirname(os.path.abspath(__file__)),f'out_{part}_{hi}.jsonl')
done=set()
if os.path.exists(fn):
    for line in open(fn): done.add(json.loads(line)['idx'])
T=time.time()
with open(fn,'a') as f:
    for idx,t in enumerate(seqs):
        if idx%nparts!=part or idx in done: continue
        if time.time()-T>budget: break
        if any(exact_u(n,t,1)==0 for n in range(64)):
            f.write(json.dumps({'idx':idx,'res':'smallzero'})+'\n'); f.flush(); continue
        Pf=Prof(t); S=Pf.twoset(48); r2=next(iter(S)); b2=(r2,r2)
        found=None
        for p in range(3,hi):
            if SPF[p]!=p or any(norm(c)%p==0 or norm(z)%p==0 for c,z in t): continue
            r=Pf.zhat_mod(Dt(p),b2)
            if r is not None and is_anchor(t,p,r): found=[p,'term']; break
            r=Pf.zhat_mod(Dj(p),b2)
            if r is None: continue
            mz,ex=mann_exact(t,p,r)
            if ex: found=[p,'joint']; break
        f.write(json.dumps({'idx':idx,'res':found})+'\n'); f.flush()
print('part',part,'done so far',len(done)+sum(1 for _ in open(fn))-len(done))
