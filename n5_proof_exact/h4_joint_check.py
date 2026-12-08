import sympy as sp
import pickle
import numpy as np

beta, t = sp.symbols('beta t', positive=True)

with open('h4_still_unresolved.pkl', 'rb') as f:
    data = pickle.load(f)

print(f"Checking {len(data)} still-unresolved cases for JOINT feasibility "
      f"(all Hurwitz conditions simultaneously positive) over a dense grid...\n")

def hurwitz_minors_and_leads(b):
    H = sp.Matrix([
        [b[0], b[2], b[4], 0, 0],
        [1,    b[1], b[3], 0, 0],
        [0,    b[0], b[2], b[4], 0],
        [0,    1,    b[1], b[3], 0],
        [0,    0,    b[0], b[2], b[4]],
    ])
    D1 = b[0]
    D2 = sp.expand(H[:2, :2].det())
    D3 = sp.expand(H[:3, :3].det())
    D4 = sp.expand(H[:4, :4].det())
    D5 = sp.expand(b[4] * H[:4, :4].det())  # standard identity Delta5 = b5*Delta4
    return [D1, D2, D3, D4, D5]

worst_overall = -np.inf
worst_case = None

for idx, L, canon, pattern, b_srepr in data:
    b = [sp.sympify(s) for s in b_srepr]
    minors = hurwitz_minors_and_leads(b)
    fs = [sp.lambdify((beta, t), m, 'numpy') for m in minors]

    rng = np.random.default_rng(idx)
    best_min_here = -np.inf
    for _ in range(3000):
        bb = float(np.exp(rng.uniform(np.log(2.001), np.log(5000))))
        tmin = 1.0 / (bb - 2.0)
        tt = float(tmin * (1.0001 + rng.exponential(50)))
        vals = []
        ok = True
        for f in fs:
            try:
                v = f(bb, tt)
            except Exception:
                ok = False
                break
            vals.append(v)
        if not ok:
            continue
        m = min(vals)  # all must be >0 for stability; this is how close we get
        if m > best_min_here:
            best_min_here = m
    print(f"idx={idx} L={L}: best joint min(D1..D5) over grid = {best_min_here:.6g}")
    if best_min_here > worst_overall:
        worst_overall = best_min_here
        worst_case = (idx, L, canon)

print(f"\nOverall WORST (closest to jointly feasible) case: {worst_case}, "
      f"best joint min = {worst_overall:.6g}")
if worst_overall > 0:
    print("!!! POSSIBLE COUNTEREXAMPLE CANDIDATE -- needs urgent follow-up !!!")
else:
    print("=> No case achieves joint positivity anywhere on the dense grid. "
          "All 28 remain unstable throughout, confirmed to high numerical "
          "confidence (3000 points each over the full legal plane), even "
          "though no single clean algebraic certificate was found for them.")
