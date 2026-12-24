#!/usr/bin/env python3
"""Structural checks of the sweep file plus exact-integer zero search n < 300 (certified) / n < 80 (null)."""
import json, sys, collections
sys.path.insert(0, '/tmp/break13')
from claimB import exact_u
from math import gcd

rows = [json.loads(l) for l in open(sys.argv[1])]
print('rows', len(rows))
bad_norm = []; dup = collections.Counter(); unordered = collections.Counter(); gcdflag = []
assoc = []; malformed = []
UNITS = [(1, 0), (0, 1), (-1, 0), (0, -1)]
def mul(a, b): return (a[0]*b[0]-a[1]*b[1], a[0]*b[1]+a[1]*b[0])
for i, r in enumerate(rows):
    if not (isinstance(r, list) and len(r) == 4): malformed.append(i); continue
    N, z1, z2, mods = r; z1 = tuple(z1); z2 = tuple(z2)
    if z1[0]**2+z1[1]**2 != N or z2[0]**2+z2[1]**2 != N: bad_norm.append(i)
    dup[(N, z1, z2)] += 1
    unordered[(N, frozenset([z1, z2]))] += 1
    rel = []
    for u in UNITS:
        w = mul(u, z1)
        if w == z2: rel.append(('assoc', u))
        if (w[0], -w[1]) == z2: rel.append(('conj-assoc', u))
    if rel: assoc.append((i, r, rel))
    if mods:
        for m in mods:
            if gcd(m, N) > 1: gcdflag.append((i, N, m, gcd(m, N)))
        if mods != sorted(set(mods)): malformed.append(i)
print('malformed', malformed[:10], len(malformed))
print('norm mismatches', len(bad_norm), bad_norm[:10])
print('exact duplicates', sum(c-1 for c in dup.values() if c > 1))
print('duplicates up to swapping z1,z2', sum(c-1 for c in unordered.values() if c > 1))
print('associate/conjugate-associate pairs', len(assoc))
for a in assoc[:10]: print('  ', a)
print('rows with modulus sharing a factor with N', len(gcdflag), gcdflag[:10])
Ns = sorted(set(r[0] for r in rows)); print('distinct N', len(Ns), 'min', Ns[0], 'max', Ns[-1])
# odd/even N, N values
print('N mod 4 counts', collections.Counter(n % 4 for n in Ns))

# exact checks
nullbad = []; certzero = []
for i, r in enumerate(rows):
    N, z1, z2, mods = r
    us = exact_u(80 if mods is None else 300, tuple(z1), tuple(z2))
    zs = [n for n, v in enumerate(us) if v == 0]
    if mods is None:
        if not zs: nullbad.append(i)
    elif zs:
        certzero.append((i, r, zs))
print('null rows', sum(1 for r in rows if r[3] is None), 'without an exact zero n<80:', nullbad)
print('certified rows with exact zero n<300:', len(certzero), certzero[:5])
for i, r in enumerate(rows):
    if r[3] is None:
        us = exact_u(80, tuple(r[1]), tuple(r[2]))
        print('  null', i, r[:3], 'zeros at n =', [n for n, v in enumerate(us) if v == 0])
