"""
Ambitious construction attempt: a genuine CTLN (graph + binary weights) with
TWO NESTED STABLE fixed points.

Background: Curto-Geneson-Morrison's 2019 result rules out nested stable
pairs with a SIZE GAP OF EXACTLY 1 (if sigma is stable, no single-vertex
removal of sigma can also be stable) -- this holds for ALL competitive TLNs,
combinatorial or not. Geneson's Nov-2025 paper exhibits nested stable pairs
with gap >= 2 (e.g. sizes 1 and 3) but ONLY for a general (real-weighted)
competitive TLN -- the construction trick used there (new neurons with
EXACTLY ZERO outgoing weight) cannot be realized in a genuine CTLN, where
every off-diagonal weight is forced to be either -1+eps or -1-delta, never
exactly zero. Whether a genuine CTLN can exhibit a nested STABLE-STABLE pair
at all appears to be open.

Construction idea: start from Geneson's verified 6-node non-clique stable
CTLN (see ../n5_search and ../../WRITEUP.md). Add ONE new node, node 7, as a
pure SINK (no outgoing edges to anyone) with a CHOSEN pattern of incoming
edges from nodes 1-6 (using the SAME global eps, delta as everyone else --
CTLN weights are not customizable per edge).

Two claims to check computationally:
  (A) tau = {7} (the singleton) is ALWAYS a target-free clique (a sink with
      no outgoing edges can never be a "target" of anything, and a
      singleton is trivially a clique) -- hence ALWAYS a stable fixed point
      of ANY CTLN with this graph, for ANY legal parameters. This needs no
      search; it is a direct consequence of known theorems.
  (B) sigma = {1,...,7} (everyone, including node 7) is ALSO a stable fixed
      point for SOME choice of node 7's incoming-edge pattern (2^6 = 64
      choices) and SOME legal (eps, delta). This is the open part we search
      for.

If (B) succeeds for some pattern/parameters, tau={7} subset sigma={1..7}
is an explicit nested STABLE-STABLE pair in a genuine CTLN -- the first
such example (as far as we can tell from the literature) and a real,
small constructive result.
"""
import numpy as np
import itertools

# ---- Geneson's verified 6-node graph (adjacency A6[i,j] = 1 means i->j) ----
n0 = 6
N6 = np.array([
    [0,0,0,0,1,1],[0,0,0,0,0,1],[0,0,0,0,0,1],
    [1,1,0,0,1,0],[0,0,1,1,0,0],[0,0,0,1,1,0],
])  # nonedge matrix: N6[a,b]=1 iff NO edge b->a
A6 = np.zeros((n0, n0), dtype=int)
for i in range(n0):
    for j in range(n0):
        if i != j:
            A6[i, j] = 1 - N6[j, i]


def build_W(A, eps, delta):
    n = A.shape[0]
    W = np.zeros((n, n))
    for i in range(n):
        for j in range(n):
            if i == j:
                continue
            W[i, j] = (-1 + eps) if A[j, i] == 1 else (-1 - delta)
    return W


def make_7node_graph(incoming_pattern):
    """incoming_pattern: length-6 tuple of 0/1, incoming_pattern[j]=1 means
    edge j->7 (0-indexed: j->6) exists. Node 7 (index 6) has NO outgoing
    edges (pure sink)."""
    A7 = np.zeros((7, 7), dtype=int)
    A7[:6, :6] = A6
    for j in range(6):
        if incoming_pattern[j]:
            A7[j, 6] = 1  # edge j -> 6 (node7)
    # node 6 (node7) has no outgoing edges: A7[6, :] stays all zero.
    return A7


def check_full_support(A, eps, delta, theta=1.0):
    n = A.shape[0]
    W = build_W(A, eps, delta)
    M = np.eye(n) - W
    try:
        x = np.linalg.solve(M, theta * np.ones(n))
    except np.linalg.LinAlgError:
        return False, None, None
    if not np.all(x > 1e-12):
        return False, x, None
    J = -np.eye(n) + W
    eigs = np.linalg.eigvals(J)
    stable = np.all(eigs.real < -1e-10)
    return stable, x, eigs


# ---- Search over all 64 incoming patterns and a grid of (eps, delta) ----
print("Searching 64 incoming-edge patterns for node 7 x parameter grid...")
best = None
results = []
eps_grid = [0.3, 0.1, 0.05, 0.02, 0.01, 0.005, 0.002, 0.001, 0.0005, 0.0001]

for pattern in itertools.product([0, 1], repeat=6):
    A7 = make_7node_graph(pattern)
    for eps in eps_grid:
        for ratio in [1.1, 1.16, 1.2, 1.3, 1.5, 2.0, 3.0]:  # delta/eps ratios to try
            delta = ratio * eps
            if not (delta > 0 and 0 < eps < delta / (1 + delta)):
                continue
            stable, x, eigs = check_full_support(A7, eps, delta)
            if stable:
                results.append((pattern, eps, delta, x.copy()))

print(f"Found {len(results)} (pattern, eps, delta) combinations with a STABLE full 7-node support.")
if results:
    pattern, eps, delta, x = results[0]
    print(f"\nFirst success: incoming pattern (which of 1-6 send edge to node7) = {pattern}")
    print(f"  eps={eps}, delta={delta}")
    print(f"  x* = {x}")
    # dedupe by pattern
    patterns_seen = sorted(set(r[0] for r in results))
    print(f"\nDistinct successful incoming patterns: {len(patterns_seen)}")
    for p in patterns_seen[:10]:
        print(f"   pattern={p}  (edges into node7 from nodes {[i+1 for i in range(6) if p[i]]})")
else:
    print("No success in this grid. Will need a finer/different search.")
