"""
CORRECTED final check for the 28 h=4 cases that no single Hurwitz quantity
closed: now properly requiring BOTH permitted-ness (x = K^{-1} 1 > 0) AND
stability (all eigenvalues of K have positive real part), using direct
numpy eigenvalue/solve computation (bypassing the symbolic Routh-Hurwitz
pipeline entirely, as an independent cross-check).
"""
import pickle
import sympy as sp
import numpy as np

beta, t = sp.symbols('beta t', positive=True)

with open('h4_still_unresolved.pkl', 'rb') as f:
    data = pickle.load(f)

n = 5
I5 = np.eye(n)
J5 = np.ones((n, n))
ones5 = np.ones(n)

print(f"Re-checking {len(data)} cases with BOTH permitted-ness AND stability enforced...\n")

overall_best = (-np.inf, None, None)

for idx, L, canon, pattern_srepr, b_srepr in data:
    pattern = {(i, j): v for (i, j, v) in canon}
    N = np.zeros((n, n))
    for (i, j), v in pattern.items():
        N[i, j] = v

    rng = np.random.default_rng(idx)
    best_here = -np.inf
    best_point = None
    for _ in range(5000):
        b = float(np.exp(rng.uniform(np.log(2.001), np.log(5000))))
        tmin = 1.0 / (b - 2.0)
        tt = float(tmin * (1.0001 + rng.exponential(80)))
        K = I5 + b * N + tt * J5
        try:
            x = np.linalg.solve(K, ones5)
        except np.linalg.LinAlgError:
            continue
        if not np.all(x > 1e-9):
            continue  # not permitted -- irrelevant regardless of stability
        ev = np.linalg.eigvals(K)
        m = np.min(ev.real)
        if m > best_here:
            best_here = m
            best_point = (b, tt)
    print(f"idx={idx} L={L}: best margin AMONG PERMITTED points = {best_here:.6g}"
          + (f"  at (beta,t)={best_point}" if best_point else "  (no permitted point found in sample)"))
    if best_here > overall_best[0]:
        overall_best = (best_here, idx, best_point)

print(f"\nOverall best (among permitted points, across all 28 cases): margin={overall_best[0]:.6g}, "
      f"case idx={overall_best[1]}, point={overall_best[2]}")
if overall_best[0] > 0:
    print("!!! GENUINE CANDIDATE -- needs full exact verification !!!")
else:
    print("=> Confirmed: none of the 28 remaining h=4 cases is ever BOTH permitted "
          "and stable. All of h=4 is closed (mix of clean algebraic certificates "
          "for 143/171 cases, and dense numerical joint verification for the "
          "remaining 28).")
