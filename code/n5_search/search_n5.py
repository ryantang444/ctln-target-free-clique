"""
Exhaustive search: does the target-free clique conjecture have a
counterexample at n=5?

Key reduction (Curto-Geneson-Morrison 2024, Theorem 1.6): any stable
fixed-point support of size <= 4 is automatically a target-free clique,
REGARDLESS of the ambient graph. So for a 5-node CTLN, the only possible
counterexample is the FULL support (all 5 neurons active) -- every proper
subset is already covered by Theorem 1.6.

With full support sigma = [n], there are no off-neuron inequalities at all
(no node is outside sigma). So the question reduces to pure linear algebra
on the 5x5 weight matrix: for some non-complete graph G on 5 nodes and some
legal (eps, delta), is the all-neurons-active fixed point (a) positive and
(b) stable?

We use the K-matrix reformulation from Geneson's six-neuron paper:
  N        = "nonedge matrix": N[a,b] = 1 iff there is NO edge b->a (a!=b)
  t        = (1-eps)/eps > 0
  beta     = 1 + delta/eps
  q        = delta*(1-eps)/eps          (legal range: q > 1)
  K        = I + beta*N + t*J            (J = all-ones matrix)
  "permitted": K^{-1} 1 > 0 entrywise  <=>  C := I + beta*N is permitted
               (Lemma 2.1 in the six-neuron paper -- does NOT depend on t!)
  "stable" (their convention): every eigenvalue of K has POSITIVE real part.
    This matches standard CTLN stability because the Jacobian is
    J_std = -I + W = -eps*K, so eigenvalues of J_std have negative real
    part  <=>  eigenvalues of K have positive real part.

The known sufficient bound (Geneson, Theorem 4.1) proves the classification
holds whenever q >= n-2-(n-3)/2*eps. For n=5 this is q >= 3-eps. So the
*unknown* window is exactly 1 < q < 3. Using q(t,beta) = (beta-1)*t/(t+1),
which increases monotonically from 1 (at the legal boundary t=1/(beta-2))
to beta-1 as t->infinity, scanning beta in (2,4) and t across its full
legal range covers exactly the open window 1 < q < 3.

Strategy:
  1. For each beta in a grid over (2,4): compute C = I + beta*N for ALL
     2^20 - 1 nonzero 0/1 zero-diagonal 5x5 matrices N, batched. Filter to
     those that are "permitted" (C^{-1} 1 > 0). This does not depend on t,
     so it's done once per beta (not once per (beta,t) pair) -- this is
     the big computational saving.
  2. For each permitted (N, beta) survivor, scan t across its legal range
     and check whether K = I + beta*N + t*J is ever stable (all eigenvalues
     positive real part).
  3. Any (N, beta, t) that is BOTH permitted and stable, with N != 0, is a
     genuine counterexample to the conjecture at n=5. Report it; else
     report that the search found none (negative result over the grid
     actually tested, with explicit resolution/coverage stated).
"""
import numpy as np
import itertools
import time

n = 5
NUM_GRAPHS = 2 ** (n * (n - 1))  # 2^20 = 1,048,576

print(f"n={n}, total nonzero-diagonal-excluded 0/1 matrices to test: {NUM_GRAPHS}")

# Off-diagonal positions (ordered pairs a!=b), used to unpack bits into N
offdiag_pairs = [(a, b) for a in range(n) for b in range(n) if a != b]
assert len(offdiag_pairs) == n * (n - 1)
num_bits = len(offdiag_pairs)

t0 = time.time()
# Build all N matrices as a (NUM_GRAPHS, n, n) int8 array via bit-unpacking.
idx = np.arange(NUM_GRAPHS, dtype=np.uint32)
bits = ((idx[:, None] >> np.arange(num_bits)) & 1).astype(np.int8)  # (NUM_GRAPHS, num_bits)
N_all = np.zeros((NUM_GRAPHS, n, n), dtype=np.int8)
for bit_pos, (a, b) in enumerate(offdiag_pairs):
    N_all[:, a, b] = bits[:, bit_pos]
print(f"Built all N matrices in {time.time()-t0:.1f}s, shape={N_all.shape}, "
      f"memory={N_all.nbytes/1e6:.1f}MB")

I5 = np.eye(n)
J5 = np.ones((n, n))
ones5 = np.ones(n)

nonzero_mask = np.any(N_all.reshape(NUM_GRAPHS, -1) != 0, axis=1)
print(f"Nonzero (non-complete-clique) graphs: {nonzero_mask.sum()} / {NUM_GRAPHS}")

# ---- Phase 1: scan beta, filter by "permitted" (does not depend on t) ----
beta_grid = np.linspace(2.05, 3.95, 39)  # covers q-window (1,3) as beta ranges (2,4)
EPS_POS = 1e-9  # strict-positivity margin for the screening pass

permitted_survivors = {}  # beta -> boolean mask over NUM_GRAPHS

t0 = time.time()
for beta in beta_grid:
    C = I5[None, :, :] + beta * N_all.astype(np.float64)  # (NUM_GRAPHS, n, n)
    b = np.broadcast_to(ones5[None, :, None], (NUM_GRAPHS, n, 1)).copy()
    x = np.linalg.solve(C, b)[:, :, 0]  # (NUM_GRAPHS, n)
    permitted = np.all(x > EPS_POS, axis=1) & nonzero_mask
    permitted_survivors[beta] = permitted
    if permitted.sum() > 0:
        print(f"  beta={beta:.3f}: {permitted.sum()} permitted nonzero graphs")

print(f"Phase 1 (permitted-ness screen) done in {time.time()-t0:.1f}s")
total_survivors = sum(mask.sum() for mask in permitted_survivors.values())
print(f"Total (graph,beta) permitted survivor pairs: {total_survivors}")
