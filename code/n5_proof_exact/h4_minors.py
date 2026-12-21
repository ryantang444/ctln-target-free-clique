import sympy as sp
import pickle
import numpy as np
import time

beta, t = sp.symbols('beta t', positive=True)

with open('h4_unresolved.pkl', 'rb') as f:
    data = pickle.load(f)

print(f"Loaded {len(data)} unresolved cases\n")

def hurwitz_minors(b):
    H = sp.Matrix([
        [b[0], b[2], b[4], 0, 0],
        [1,    b[1], b[3], 0, 0],
        [0,    b[0], b[2], b[4], 0],
        [0,    1,    b[1], b[3], 0],
        [0,    0,    b[0], b[2], b[4]],
    ])
    return [sp.expand(H[:k, :k].det()) for k in range(2, 5)]  # Delta2, Delta3, Delta4

def always_nonpositive_numeric(expr, trials=600, seed=0):
    f = sp.lambdify((beta, t), expr, 'numpy')
    rng = np.random.default_rng(seed)
    max_val = -np.inf
    for _ in range(trials):
        b = float(np.exp(rng.uniform(np.log(2.001), np.log(5000))))
        tmin = 1.0 / (b - 2.0)
        tt = float(tmin * (1.0001 + rng.exponential(50)))
        try:
            v = f(b, tt)
        except Exception:
            continue
        if np.isfinite(v) and v > max_val:
            max_val = v
    return max_val, (max_val <= 1e-6)

t0 = time.time()
closed_by_minor = []
still_unresolved = []

for i, (idx, L, canon, pattern, b_srepr) in enumerate(data):
    b = [sp.sympify(s) for s in b_srepr]
    D2, D3, D4 = hurwitz_minors(b)
    found = None
    for name, expr in [('Delta2', D2), ('Delta3', D3), ('Delta4', D4)]:
        maxval, ok = always_nonpositive_numeric(expr, trials=400)
        if ok:
            found = (name, expr, maxval)
            break
    if found:
        closed_by_minor.append((idx, L, canon, found))
    else:
        still_unresolved.append((idx, L, canon, pattern, b))
    if i % 15 == 0:
        print(f"  {i}/{len(data)}  closed_so_far={len(closed_by_minor)}  "
              f"unresolved_so_far={len(still_unresolved)}  elapsed={time.time()-t0:.1f}s")

print(f"\nDone in {time.time()-t0:.1f}s")
print(f"Closed by a Hurwitz minor <= 0: {len(closed_by_minor)} / {len(data)}")
print(f"Still unresolved: {len(still_unresolved)} / {len(data)}")

print("\nSample minor-closures:")
for idx, L, canon, (name, expr, maxval) in closed_by_minor[:8]:
    print(f"  idx={idx} L={L}: {name} <= 0 (max sampled={maxval:.4g})")

print("\nStill-unresolved cases (L, canon):")
for idx, L, canon, pattern, b in still_unresolved:
    print(f"  idx={idx} L={L} canon={canon}")

with open('h4_still_unresolved.pkl', 'wb') as f:
    pickle.dump([(idx, L, canon, pattern, [sp.srepr(x) for x in b]) for idx, L, canon, pattern, b in still_unresolved], f)
