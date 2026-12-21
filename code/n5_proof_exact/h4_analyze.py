import sympy as sp
import itertools
import time
import pickle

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

def hurwitz_minors(b):
    # b = [b1,b2,b3,b4,b5], standard Hurwitz matrix for monic quintic
    H = sp.Matrix([
        [b[0], b[2], b[4], 0, 0],
        [1,    b[1], b[3], 0, 0],
        [0,    b[0], b[2], b[4], 0],
        [0,    1,    b[1], b[3], 0],
        [0,    0,    b[0], b[2], b[4]],
    ])
    minors = []
    for k in range(1, 6):
        minors.append(sp.simplify(H[:k, :k].det()))
    return minors

t0 = time.time()
results = []
for idx, (canon, pattern) in enumerate(seen_canon.items()):
    K = build_K(pattern)
    cp = K.charpoly()
    z = cp.gens[0]
    coeffs = sp.Poly(cp.as_expr(), z).all_coeffs()  # degree 5, 6 coeffs
    coeffs = [sp.expand(c) for c in coeffs]
    a1, a2, a3, a4, a5 = coeffs[1:6]
    b = [sp.expand(-a1), sp.expand(a2), sp.expand(-a3), sp.expand(a4), sp.expand(-a5)]
    L = sum(pattern.values())
    results.append((idx, L, canon, pattern, b))
    if idx % 20 == 0:
        print(f"  {idx}/{len(seen_canon)} done, elapsed={time.time()-t0:.1f}s")

print(f"All characteristic polynomials extracted in {time.time()-t0:.1f}s")

with open('h4_results.pkl', 'wb') as f:
    pickle.dump([(idx, L, canon, pattern, [str(x) for x in b]) for idx, L, canon, pattern, b in results], f)
print("Saved h4_results.pkl")
