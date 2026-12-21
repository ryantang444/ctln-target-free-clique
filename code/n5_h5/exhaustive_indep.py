"""
Fully independent exhaustive scan over ALL 2^20-1 nonzero N at n=5.

Differences from the earlier n5_search scripts (deliberately independent):
  * parameterizes the legal region by (beta, u) with u = t*(beta-2) > 1,
    so the grid automatically respects legality everywhere, including the
    beta -> 2+ corner where t must blow up and the beta -> inf corner where
    t may be tiny.  The old script's (beta in (2,4), t geomspace) grid
    could not reach small-t/large-beta at all.
  * beta spans (2, 1e5); u spans (1, 1e8).
  * records max margin per graph among PERMITTED points only (the gotcha
    flagged in STATUS.md), and separately the max margin ignoring
    permittedness, so we can see how much work permittedness is doing.
"""
import numpy as np, time

n = 5
NG = 2 ** (n * (n - 1))
pairs = [(a, b) for a in range(n) for b in range(n) if a != b]
idx = np.arange(NG, dtype=np.uint32)
N_all = np.zeros((NG, n, n), dtype=np.int8)
for k, (a, b) in enumerate(pairs):
    N_all[:, a, b] = ((idx >> k) & 1).astype(np.int8)

h = np.load('h_arr.npy'); L = np.load('L_arr.npy')
nz = L > 0

I5 = np.eye(n); J5 = np.ones((n, n)); o5 = np.ones(n)
best_perm = np.full(NG, -np.inf)      # best margin among permitted points
best_any  = np.full(NG, -np.inf)      # best margin ignoring permittedness
best_pt   = np.zeros((NG, 2))

# legal region grid in (beta, u), u = t(beta-2) > 1
betas = np.concatenate([
    2.0 + np.geomspace(1e-6, 1.0, 40),      # beta -> 2+ corner
    np.geomspace(3.0, 1e5, 40),             # out to very large beta
])
us = np.geomspace(1.0 + 1e-9, 1e8, 46)

CH = 1 << 17
t0 = time.time()
for bi, beta in enumerate(betas):
    Nf = None
    # permittedness depends only on C = I + beta*N (t-independent, verified
    # below by Sherman-Morrison): K^{-1}1 = C^{-1}1 / (1 + t*1'C^{-1}1)
    permitted = np.zeros(NG, dtype=bool)
    for s in range(0, NG, CH):
        e = min(s + CH, NG)
        C = I5 + beta * N_all[s:e].astype(np.float64)
        x = np.linalg.solve(C, o5)
        permitted[s:e] = np.all(x > 1e-12, axis=1)
    permitted &= nz
    for u in us:
        t = u / (beta - 2.0)
        for s in range(0, NG, CH):
            e = min(s + CH, NG)
            K = I5 + beta * N_all[s:e].astype(np.float64) + t * J5
            m = np.min(np.linalg.eigvals(K).real, axis=1)
            sl = slice(s, e)
            np.maximum(best_any[sl], m, out=best_any[sl])
            mp = np.where(permitted[sl], m, -np.inf)
            imp = mp > best_perm[sl]
            if imp.any():
                gi = np.arange(s, e)[imp]
                best_perm[gi] = mp[imp]
                best_pt[gi, 0] = beta; best_pt[gi, 1] = t
    print(f"[{time.time()-t0:7.1f}s] beta={beta:12.5g}  permitted={permitted.sum():>7d}  "
          f"running max margin(permitted)={best_perm.max():+.8f}", flush=True)

np.save('best_perm.npy', best_perm); np.save('best_pt.npy', best_pt)
np.save('best_any.npy', best_any)

print("\n=== RESULT BY h-CLASS (max margin among permitted points) ===")
for hv in range(2, 6):
    m = nz & (h == hv)
    bp = best_perm[m]
    fin = bp[np.isfinite(bp)]
    print(f" h={hv}: {m.sum():>8d} graphs | ever permitted: {np.isfinite(bp).sum():>8d} | "
          f"max margin = {fin.max() if fin.size else float('nan'):+.8f}")
print(f"\nGLOBAL max margin among permitted = {best_perm.max():+.8f}  "
      f"(>0 would be a counterexample)")
print(f"Max margin IGNORING permittedness  = {best_any.max():+.8f}  "
      f"(shows how much permittedness is doing)")
