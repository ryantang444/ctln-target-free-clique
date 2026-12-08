"""
Directly test the coverage gap flagged in review: the original search
(search_n5_full.py) only scanned beta in (2.02, 3.98). For beta > 4, small
t ALSO gives q < 3 (the unresolved window), and those (beta,t) pairs were
never tested. This script tests them directly, across ALL 1,048,575
nonzero graphs, for a wide range of large beta.

For fixed beta > 1, q(t,beta) = (beta-1)*t/(t+1) increases from 1 (at the
legal boundary t = 1/(beta-2)) to beta-1 as t -> infinity. For beta > 4,
q < 3 holds only for t < t_q3 := 3/(beta-4) (solving q=3 for t). So for
each large beta we scan the FULL legal range t in (t_min, t_q3), which
stays entirely inside the unresolved window 1 < q < 3.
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
nonzero_mask = np.any(N_all.reshape(NUM_GRAPHS, -1) != 0, axis=1)

I5 = np.eye(n)
J5 = np.ones((n, n))
ones5 = np.ones(n)
EPS_POS = 1e-9

best_margin = np.full(NUM_GRAPHS, -np.inf)
best_params = np.zeros((NUM_GRAPHS, 2))

beta_grid = [4.5, 5, 6, 8, 10, 15, 20, 30, 50, 75, 100, 200, 500, 1000, 5000, 20000]

t0 = time.time()
for beta in beta_grid:
    C = I5[None, :, :] + beta * N_all
    b = np.broadcast_to(ones5[None, :, None], (NUM_GRAPHS, n, 1)).copy()
    x = np.linalg.solve(C, b)[:, :, 0]
    permitted = np.all(x > EPS_POS, axis=1) & nonzero_mask
    sel = np.where(permitted)[0]
    if sel.size == 0:
        print(f"beta={beta}: 0 permitted graphs")
        continue
    Nsel = N_all[sel]

    t_min = 1.0 / (beta - 2.0)
    if beta > 4:
        t_q3 = 3.0 / (beta - 4.0)
    else:
        t_q3 = t_min * 2000 + 2000  # beta in (2,4]: q<3 holds for ALL legal t here anyway

    t_hi = max(t_min * 1.02, min(t_q3 * 0.999, t_min * 5000 + 5000))
    if t_hi <= t_min * 1.001:
        print(f"beta={beta}: q<3 window for t is empty/degenerate (t_min={t_min:.4g}, t_q3={t_q3:.4g})")
        continue
    t_grid = np.geomspace(t_min * 1.001, t_hi, 50)

    local_best = -np.inf
    for t in t_grid:
        K = I5[None, :, :] + beta * Nsel + t * J5[None, :, :]
        ev = np.linalg.eigvals(K)
        margin = np.min(ev.real, axis=1)
        improve = margin > best_margin[sel]
        if np.any(improve):
            idxs = np.array(sel)[improve]
            best_margin[idxs] = margin[improve]
            best_params[idxs, 0] = beta
            best_params[idxs, 1] = t
        local_best = max(local_best, margin.max())
    q_hi = (beta - 1) * t_hi / (t_hi + 1)
    print(f"beta={beta:>7}: permitted={sel.size:>7}  t range [{t_min:.4g}, {t_hi:.4g}]  "
          f"q range [1, {q_hi:.4f}]  best margin this beta={local_best:.6f}  "
          f"elapsed={time.time()-t0:.1f}s")

print(f"\nOverall best margin across ALL tested (beta,t), beta up to {beta_grid[-1]}: "
      f"{best_margin.max():.8f}")
n_counterex = np.sum(best_margin > 0)
print(f"Number of graphs ever achieving a positive margin: {n_counterex}")
if n_counterex > 0:
    bi = int(np.argmax(best_margin))
    print(f"!!! POTENTIAL COUNTEREXAMPLE at graph {bi}, beta={best_params[bi,0]}, t={best_params[bi,1]}")
