"""
Full exhaustive search (phase 1 + phase 2) for a target-free-clique-
conjecture counterexample at n=5, full support only (see search_n5.py for
the full derivation/justification of this reduction).

For each beta in (2,4) [covers the unknown q-window (1,3)]:
  - compute C = I + beta*N for all 2^20-1 nonzero N, filter to "permitted"
    (Lemma 2.1: permitted-ness of K=C+tJ doesn't depend on t)
  - for the permitted survivors, scan t across its legal range
    (t > 1/(beta-2)) and compute eigenvalues of K = I + beta*N + t*J
  - track, for every graph, the best (most positive) minimum-real-part
    eigenvalue ever observed across all (beta,t) tried. If this ever
    becomes positive, "stable" (in Geneson's convention) is achieved and
    we have a genuine counterexample candidate (full support, non-clique,
    stable, positive).
"""
import numpy as np
import time

n = 5
NUM_GRAPHS = 2 ** (n * (n - 1))

offdiag_pairs = [(a, b) for a in range(n) for b in range(n) if a != b]
num_bits = len(offdiag_pairs)

idx = np.arange(NUM_GRAPHS, dtype=np.uint32)
bits = ((idx[:, None] >> np.arange(num_bits)) & 1).astype(np.int8)
N_all = np.zeros((NUM_GRAPHS, n, n), dtype=np.float64)
for bit_pos, (a, b) in enumerate(offdiag_pairs):
    N_all[:, a, b] = bits[:, bit_pos]

I5 = np.eye(n)
J5 = np.ones((n, n))
ones5 = np.ones(n)
nonzero_mask = np.any(N_all.reshape(NUM_GRAPHS, -1) != 0, axis=1)

best_margin = np.full(NUM_GRAPHS, -np.inf)  # best min-real-part eigenvalue ever seen
best_params = np.zeros((NUM_GRAPHS, 2))      # (beta, t) achieving best_margin

beta_grid = np.linspace(2.02, 3.98, 60)
EPS_POS = 1e-9

t_start = time.time()
for bi, beta in enumerate(beta_grid):
    C = I5[None, :, :] + beta * N_all
    b = np.broadcast_to(ones5[None, :, None], (NUM_GRAPHS, n, 1)).copy()
    x = np.linalg.solve(C, b)[:, :, 0]
    permitted = np.all(x > EPS_POS, axis=1) & nonzero_mask
    sel = np.where(permitted)[0]
    if sel.size == 0:
        continue
    Nsel = N_all[sel]  # (S, n, n)

    t_min = 1.0 / (beta - 2.0)
    t_grid = np.geomspace(t_min * 1.001, max(t_min * 1.001, 1.0) * 500 + 500, 60)

    for t in t_grid:
        K = I5[None, :, :] + beta * Nsel + t * J5[None, :, :]
        ev = np.linalg.eigvals(K)
        margin = np.min(ev.real, axis=1)  # (S,)
        improve = margin > best_margin[sel]
        if np.any(improve):
            idx_improve = sel[improve]
            best_margin[idx_improve] = margin[improve]
            best_params[idx_improve, 0] = beta
            best_params[idx_improve, 1] = t
    if bi % 10 == 0:
        elapsed = time.time() - t_start
        print(f"  beta #{bi}/{len(beta_grid)} = {beta:.3f}  permitted={sel.size}  "
              f"elapsed={elapsed:.1f}s  current max best_margin={best_margin.max():.6f}")

print(f"\nTotal search time: {time.time()-t_start:.1f}s")
print(f"Max best_margin over all graphs (want > 0 for a counterexample): {best_margin.max():.8f}")

n_candidates = np.sum(best_margin > 0)
print(f"Number of graphs that ever achieved stability (margin>0): {n_candidates}")

if n_candidates > 0:
    cand_idx = np.where(best_margin > 0)[0]
    print("CANDIDATES FOUND:")
    for ci in cand_idx[:20]:
        print(f"  graph index {ci}, margin={best_margin[ci]:.6f}, "
              f"(beta,t)={best_params[ci]}")
        print("  N matrix:\n", N_all[ci])
else:
    # report closest-to-stable near-misses for diagnostic purposes
    order = np.argsort(-best_margin)
    print("\nNo counterexample found. Top 10 closest-to-stable nonzero graphs:")
    for oi in order[:10]:
        print(f"  graph index {oi}, best_margin={best_margin[oi]:.8f}, "
              f"(beta,t)={best_params[oi]}")

np.save("best_margin.npy", best_margin)
np.save("best_params.npy", best_params)
print("\nSaved best_margin.npy and best_params.npy for further analysis.")
