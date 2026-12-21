"""
Corroborating numeric scan, with a SAFE precision envelope.

The first attempt at this (dense_scan.py) pushed t to ~1e15, where the O(1)
part of K = I + beta*N + t*J falls below double-precision resolution against
the t*J part; the eigenvalues it returned there were noise and it reported a
spurious margin of exactly +1.0 for every class, h=2 included.  Lesson worth
keeping: never evaluate this family by floating-point eigenvalues at large t.

Here t <= 1e6 and beta <= 1e4, so the O(1) part is resolved to ~1e-10
relative -- comfortably inside double precision.  The large-t regime is NOT
covered numerically; it is covered exactly by Lemma B and by the Hurwitz
certificates, which are polynomial identities valid for all t.
"""
import numpy as np, time

n = 5
pairs = [(a, b) for a in range(n) for b in range(n) if a != b]
reps = np.load('reps.npy'); h = np.load('h_arr.npy'); L = np.load('L_arr.npy')
R = len(reps)
Nr = np.zeros((R, n, n))
for i, c in enumerate(reps):
    for k, (a, b) in enumerate(pairs):
        if (int(c) >> k) & 1:
            Nr[i, a, b] = 1.0
I5 = np.eye(n); J5 = np.ones((n, n)); o5 = np.ones(n)

betas = np.concatenate([2.0 + np.geomspace(1e-6, 1.0, 120),
                        np.geomspace(3.0, 1e4, 120)])
best = np.full(R, -np.inf); bpt = np.zeros((R, 2)); ep = np.zeros(R, bool)
t0 = time.time()
for bi, beta in enumerate(betas):
    x = np.linalg.solve(I5 + beta * Nr, o5)
    perm = np.all(x > 1e-12, axis=1); ep |= perm
    if not perm.any():
        continue
    sel = np.where(perm)[0]; Ns = Nr[sel]
    tmin = 1.0 / (beta - 2.0)
    if tmin > 1e6:
        continue                      # outside the safe envelope: skip, not fake
    ts = np.geomspace(tmin * (1 + 1e-9), 1e6, 200)
    for t in ts:
        K = I5 + beta * Ns + t * J5
        m = np.min(np.linalg.eigvals(K).real, axis=1)
        imp = m > best[sel]
        if imp.any():
            gi = sel[imp]; best[gi] = m[imp]
            bpt[gi, 0] = beta; bpt[gi, 1] = t
print(f"scan time {time.time()-t0:.1f}s")
np.save('safe_best.npy', best)
print("\n=== max margin among permitted points (t<=1e6, beta<=1e4), by h ===")
for hv in range(2, 6):
    m = h[reps] == hv
    f = best[m][np.isfinite(best[m])]
    print(f" h={hv}: {m.sum():>5d} classes | scanned-permitted {np.isfinite(best[m]).sum():>5d}"
          f" | max margin {f.max() if f.size else float('nan'):+.9f}")
print(f"\nGLOBAL max margin = {best.max():+.9f}   (>0 would be a counterexample)")
k = int(np.argmax(best))
print(f"argmax: code {reps[k]} h={h[reps[k]]} L={L[reps[k]]} "
      f"beta={bpt[k,0]:.6f} t={bpt[k,1]:.4g}")
print(f"  1-beta/2 at that beta = {1-bpt[k,0]/2:+.9f}  (the cyclic cap)")
