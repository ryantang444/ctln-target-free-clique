"""
Dense ground-truth scan over the 9390 h=5 isomorphism classes (and, for
cross-checking the earlier work, the 202 h=4 / 13 h=3 / 2 h=2 classes too).

Grid is laid out in (beta, u) with u = t*(beta-2) > 1, which covers the legal
region uniformly including BOTH hard corners:
   beta -> 2+  (t must blow up)      and     beta -> inf (t may be tiny).
Records, per class, the best (least-negative) min-real-part eigenvalue of K
over all grid points where the class is PERMITTED.
"""
import numpy as np, time

n = 5
pairs = [(a, b) for a in range(n) for b in range(n) if a != b]
reps = np.load('reps.npy')            # ALL classes, every h
h = np.load('h_arr.npy'); L = np.load('L_arr.npy')
R = len(reps)

Nr = np.zeros((R, n, n))
for i, code in enumerate(reps):
    for k, (a, b) in enumerate(pairs):
        if (int(code) >> k) & 1:
            Nr[i, a, b] = 1.0

I5 = np.eye(n); J5 = np.ones((n, n)); o5 = np.ones(n)

betas = np.concatenate([2.0 + np.geomspace(1e-7, 1.0, 110),
                        np.geomspace(3.0 + 1e-9, 1e6, 110)])
us = np.geomspace(1 + 1e-9, 1e9, 180)

best = np.full(R, -np.inf); bpt = np.zeros((R, 2))
everperm = np.zeros(R, dtype=bool)
t0 = time.time()
for bi, beta in enumerate(betas):
    C = I5 + beta * Nr
    x = np.linalg.solve(C, o5)
    perm = np.all(x > 1e-13, axis=1)          # t-free (Lemma A)
    everperm |= perm
    if not perm.any():
        continue
    sel = np.where(perm)[0]
    Ns = Nr[sel]
    for u in us:
        t = u / (beta - 2.0)
        K = I5 + beta * Ns + t * J5
        m = np.min(np.linalg.eigvals(K).real, axis=1)
        imp = m > best[sel]
        if imp.any():
            gi = sel[imp]
            best[gi] = m[imp]; bpt[gi, 0] = beta; bpt[gi, 1] = t
    if bi % 20 == 0:
        print(f"[{time.time()-t0:7.1f}s] beta={beta:12.6g} perm={perm.sum():>5d} "
              f"max={best.max():+.9f}", flush=True)

np.save('ds_best.npy', best); np.save('ds_bpt.npy', bpt)
np.save('ds_everperm.npy', everperm)
print(f"\ntotal {time.time()-t0:.1f}s")
print("=== max margin among permitted grid points, by h ===")
for hv in range(2, 6):
    m = h[reps] == hv
    b = best[m]; f = b[np.isfinite(b)]
    print(f" h={hv}: {m.sum():>5d} classes | ever permitted {everperm[m].sum():>5d} | "
          f"max margin {f.max() if f.size else float('nan'):+.9f}")
print(f"\nGLOBAL max margin = {best.max():+.9f}   (>0 => counterexample)")
k = int(np.argmax(best))
print(f"argmax: class code {reps[k]}, h={h[reps[k]]}, L={L[reps[k]]}, "
      f"(beta,t)={bpt[k]}")
print(Nr[k].astype(int))
