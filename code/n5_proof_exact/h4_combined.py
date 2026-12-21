import sympy as sp
import itertools
import time
import numpy as np

beta, t = sp.symbols('beta t', positive=True)
n = 5

def build_K(local_pattern):
    N = sp.zeros(n, n)
    for (i, j), v in local_pattern.items():
        N[i, j] = v
    return sp.eye(n) + beta * N + t * sp.ones(n, n)

def canonical_form(pattern, h):
    best = None
    for perm in itertools.permutations(range(h)):
        relabeled = tuple(sorted((perm[i], perm[j], v) for (i, j), v in pattern.items()))
        if best is None or relabeled < best:
            best = relabeled
    return best

pairs = [(i, j) for i in range(4) for j in range(4) if i != j]
seen_canon = {}
for bits in itertools.product([0, 1], repeat=12):
    L = sum(bits)
    if L < 5:
        continue
    pattern = {pairs[k]: bits[k] for k in range(12)}
    c = canonical_form(pattern, 4)
    if c not in seen_canon:
        seen_canon[c] = pattern

print(f"Processing {len(seen_canon)} isomorphism classes...")

def always_nonpositive_numeric(expr, trials=600, seed=0):
    f = sp.lambdify((beta, t), expr, 'numpy')
    rng = np.random.default_rng(seed)
    max_val = -np.inf
    argmax = None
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
            argmax = (b, tt)
    return max_val, (max_val <= 1e-6), argmax

t0 = time.time()
closed_simple = []
unresolved = []

for idx, (canon, pattern) in enumerate(seen_canon.items()):
    K = build_K(pattern)
    cp = K.charpoly()
    z = cp.gens[0]
    coeffs = sp.Poly(cp.as_expr(), z).all_coeffs()
    a1, a2, a3, a4, a5 = [sp.expand(c) for c in coeffs[1:6]]
    b1, b2, b3, b4, b5 = sp.expand(-a1), sp.expand(a2), sp.expand(-a3), sp.expand(a4), sp.expand(-a5)
    L = sum(pattern.values())

    found = None
    for name, expr in [('b1', b1), ('b2', b2), ('b3', b3), ('b4', b4), ('b5', b5)]:
        maxval, ok, argmax = always_nonpositive_numeric(expr, trials=400)
        if ok:
            found = (name, expr, maxval)
            break
    if found:
        closed_simple.append((idx, L, canon, found))
    else:
        unresolved.append((idx, L, canon, pattern, (b1, b2, b3, b4, b5)))

    if idx % 20 == 0:
        print(f"  {idx}/{len(seen_canon)}  closed_so_far={len(closed_simple)}  "
              f"unresolved_so_far={len(unresolved)}  elapsed={time.time()-t0:.1f}s")

print(f"\nDone in {time.time()-t0:.1f}s")
print(f"Closed by a simple b_i<=0: {len(closed_simple)} / {len(seen_canon)}")
print(f"Still unresolved (need full Hurwitz minors): {len(unresolved)} / {len(seen_canon)}")

print("\nSample closures:")
for idx, L, canon, (name, expr, maxval) in closed_simple[:10]:
    print(f"  idx={idx} L={L}: {name} <= 0 (max sampled={maxval:.4g}); factored = {sp.factor(expr)}")

print("\nUnresolved cases (L, canon):")
for idx, L, canon, pattern, bs in unresolved:
    print(f"  idx={idx} L={L}  canon={canon}")

import pickle
with open('h4_unresolved.pkl', 'wb') as f:
    pickle.dump([(idx, L, canon, pattern, [sp.srepr(x) for x in bs]) for idx, L, canon, pattern, bs in unresolved], f)
print(f"\nSaved {len(unresolved)} unresolved cases to h4_unresolved.pkl (using srepr for safe round-trip)")
