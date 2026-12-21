"""
INDEPENDENT re-derivation of the n=5 census (does not reuse any earlier script).

Conventions (re-verified from scratch):
  N_{ab} = 1 iff there is NO edge b->a  (a != b);  N has zero diagonal.
  K = I + beta*N + t*J
  legal: beta > 2, t > 0, t*(beta-2) > 1
  "permitted": x = K^{-1} 1 > 0 entrywise
  "stable":    every eigenvalue of K has POSITIVE real part
  counterexample  <=>  some nonzero N that is both permitted and stable
                       at some legal (beta,t).

  h = #{i : row i of N nonzero OR col i of N nonzero}   (nonisolated indices)
  r = 5 - h                                              (hub vertices)
"""
import numpy as np
from itertools import permutations

n = 5
NG = 2 ** (n * (n - 1))
pairs = [(a, b) for a in range(n) for b in range(n) if a != b]

idx = np.arange(NG, dtype=np.uint32)
bits = ((idx[:, None] >> np.arange(len(pairs))) & 1).astype(np.int8)
N_all = np.zeros((NG, n, n), dtype=np.int8)
for k, (a, b) in enumerate(pairs):
    N_all[:, a, b] = bits[:, k]
del bits

rowany = np.any(N_all != 0, axis=2)   # (NG,5)
colany = np.any(N_all != 0, axis=1)
h = np.sum(rowany | colany, axis=1)
L = N_all.reshape(NG, -1).sum(axis=1).astype(np.int32)
nz = L > 0

print("h distribution over the 2^20-1 nonzero N:")
for hv in range(6):
    m = nz & (h == hv)
    if m.sum():
        print(f"  h={hv}  r={5-hv}:  {m.sum():>8d} graphs   L range [{L[m].min()},{L[m].max()}]")
print(f"  total nonzero: {nz.sum()}  (expected {NG-1})")

# --- sanity check on the claimed L >= h+1 stability requirement -----------
print("\nMin L observed per h (combinatorial lower bound on L):")
for hv in range(2, 6):
    m = nz & (h == hv)
    print(f"  h={hv}: min L = {L[m].min()},  claimed stability needs L >= h+1 = {hv+1}"
          f"  -> {'binding' if L[m].min() < hv+1 else 'not binding'}")

np.save('h_arr.npy', h)
np.save('L_arr.npy', L)
