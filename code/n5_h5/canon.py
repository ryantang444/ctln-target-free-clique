"""
Canonicalize all 2^20-1 nonzero 5x5 nonedge matrices N under the S_5 action
N -> P N P^T (relabelling vertices).  Produces one representative per
isomorphism class, tagged with h and L.
"""
import numpy as np
from itertools import permutations

n = 5
pairs = [(a, b) for a in range(n) for b in range(n) if a != b]
bitpos = {p: k for k, p in enumerate(pairs)}
NG = 1 << len(pairs)

codes = np.arange(NG, dtype=np.uint32)
canon = codes.copy()
for sg in permutations(range(n)):
    if sg == tuple(range(n)):
        continue
    out = np.zeros(NG, dtype=np.uint32)
    for (a, b), k in bitpos.items():
        kk = bitpos[(sg[a], sg[b])]
        out |= (((codes >> np.uint32(k)) & np.uint32(1)) << np.uint32(kk))
    np.minimum(canon, out, out=canon)

h = np.load('h_arr.npy'); L = np.load('L_arr.npy')
reps = np.unique(canon[1:])          # drop N=0
print(f"nonzero graphs: {NG-1}   isomorphism classes: {len(reps)}")
np.save('canon_map.npy', canon)
np.save('reps.npy', reps)

# class sizes, and census by (h,L)
for hv in range(2, 6):
    m = reps[h[reps] == hv]
    print(f"  h={hv}: {len(m):>5d} classes  (L from {L[m].min()} to {L[m].max()})")

h5 = reps[h[reps] == 5]
np.save('reps_h5.npy', h5)
print(f"\nh=5 classes: {len(h5)}")
import collections
c = collections.Counter(int(L[g]) for g in h5)
print("  by L:", dict(sorted(c.items())))
