import sympy as sp
import pickle
import numpy as np

beta, t = sp.symbols('beta t', positive=True)

with open('h4_results.pkl', 'rb') as f:
    data = pickle.load(f)

print(f"Loaded {len(data)} cases\n")

closed_by_simple_sign = []   # one of b1..b5 provably <=0 throughout legal region
closed_by_minor = []         # one of Delta2..Delta5 provably <=0 (factors nicely)
unresolved = []              # needs numeric fallback

def always_nonpositive_numeric(expr_f, trials=3000, seed=0):
    """Numeric scan over a WIDE legal-region sample; returns True if expr
    stays <= ~0 everywhere sampled (strong evidence, not proof)."""
    rng = np.random.default_rng(seed)
    max_val = -np.inf
    for _ in range(trials):
        b = np.exp(rng.uniform(np.log(2.001), np.log(5000)))  # beta, log-spaced
        tmin = 1.0 / (b - 2.0)
        tt = tmin * (1.0001 + rng.exponential(50))
        v = expr_f(b, tt)
        if np.isfinite(v):
            max_val = max(max_val, v)
    return max_val, max_val <= 1e-6

for idx, L, canon, pattern, b_strs in data:
    b = [sp.sympify(s) for s in b_strs]
    b1, b2, b3, b4, b5 = b

    # quick simple-sign check first (cheapest)
    simple_neg = None
    for name, expr in [('b1', b1), ('b2', b2), ('b3', b3), ('b4', b4), ('b5', b5)]:
        fac = sp.factor(expr)
        f = sp.lambdify((beta, t), fac, 'numpy')
        maxval, ok = always_nonpositive_numeric(f, trials=800)
        if ok:
            simple_neg = (name, fac, maxval)
            break
    if simple_neg:
        closed_by_simple_sign.append((idx, L, canon, simple_neg))
        continue
    unresolved.append((idx, L, canon, pattern, b))

print(f"Closed immediately by a simple b_i <= 0 (numerically, to be factor-verified): "
      f"{len(closed_by_simple_sign)} / {len(data)}")
print(f"Remaining (need Hurwitz minors Delta2..Delta5): {len(unresolved)} / {len(data)}")

with open('h4_unresolved_stage1.pkl', 'wb') as f:
    pickle.dump([(idx, L, canon, pattern, [str(x) for x in b]) for idx, L, canon, pattern, b in unresolved], f)

# print a few examples of the simple closures found
print("\nSample of simple closures:")
for idx, L, canon, (name, fac, maxval) in closed_by_simple_sign[:8]:
    print(f"  idx={idx} L={L}: {name} = {fac}  (max sampled value: {maxval:.4g})")
