"""Independent checks of the 13 joint anchors found between 10,000 and 100,000 (run.py output)."""
import sys, os, json, glob, random
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lib import *
new = []
here = os.path.dirname(os.path.abspath(__file__))
files = glob.glob(os.path.join(here, 'out_*_100000.jsonl')) or [os.path.join(here, 'anchors_100000.jsonl')]
for f in files:
    for l in open(f):
        d = json.loads(l); r = d['res']
        if r and r != 'smallzero' and r[1] == 'joint' and r[0] >= 10000: new.append((d['idx'], r[0]))
new.sort(); assert len(new) == 13, len(new)
random.seed(3)
for idx, p in new:
    t = seqs[idx]
    assert all(exact_u(n, t, 1) != 0 for n in range(201))
    Pf = Prof(t); r2 = next(iter(Pf.twoset(48))); b2 = (r2, r2)
    assert Pf.nu(p, 3, b2) == 0                       # p-adic part of the profinite zero is 0 mod p^3
    D = Dj(p); r = Pf.zhat_mod(D, b2)
    assert mann_exact(t, p, r) == (True, True)
    for _ in range(20):                               # v_p(u(n)) = v_p(n) on the anchor class
        s = random.randrange(0, 3); m2 = p**(s+1); x = (p**s * random.randrange(1, p)) % m2
        n = r + D*(((x - r)*pow(D, -1, m2)) % m2) + D*m2*random.randrange(1, 10**6)
        val = u_mod(n, t, 1, p**5); v = 0
        while val % p == 0 and v < 5: val //= p; v += 1
        assert v == s
    print(idx, p, t, 'ok')
print('all 13 verified')
