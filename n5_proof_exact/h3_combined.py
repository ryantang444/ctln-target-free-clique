import sympy as sp
import itertools

beta, t = sp.symbols('beta t', positive=True)
n = 5

def build_K(local_pattern):
    N = sp.zeros(n, n)
    for (i, j), v in local_pattern.items():
        N[i, j] = v
    return sp.eye(n) + beta * N + t * sp.ones(n, n)

def canonical_form(pattern):
    best = None
    for perm in itertools.permutations(range(3)):
        relabeled = tuple(sorted((perm[i], perm[j], v) for (i, j), v in pattern.items()))
        if best is None or relabeled < best:
            best = relabeled
    return best

pairs = [(i, j) for i in range(3) for j in range(3) if i != j]
seen_canon = {}
for bits in itertools.product([0, 1], repeat=6):
    pattern = {pairs[k]: bits[k] for k in range(6)}
    L = sum(bits)
    if L < 4:
        continue
    c = canonical_form(pattern)
    if c not in seen_canon:
        seen_canon[c] = pattern

print(f"Isomorphism classes with L in {{4,5,6}}: {len(seen_canon)}\n")

for canon, pattern in seen_canon.items():
    K = build_K(pattern)
    cp = K.charpoly()
    z = cp.gens[0]  # use charpoly's own symbol, not a separately-declared one
    full_poly = cp.as_expr()
    # K has eigenvalue exactly 1 with multiplicity r-1=1 on the isolated
    # subspace U (verified: Kx=x there), so standard charpoly det(zI-K)
    # has a factor of (z-1), not (z+1).
    quotient, remainder = sp.div(sp.Poly(full_poly, z), sp.Poly(z - 1, z))
    remainder_expr = sp.simplify(remainder.as_expr())
    L = sum(pattern.values())
    print(f"--- L={L}, pattern(edges present as (i,j,missing?)): {canon} ---")
    print(f"  remainder after /(z-1): {remainder_expr}")

    qcoeffs = sp.Poly(sp.expand(quotient.as_expr()), z).all_coeffs()
    qcoeffs = [sp.simplify(c) for c in qcoeffs]
    a1, a2, a3, a4 = qcoeffs[1], qcoeffs[2], qcoeffs[3], qcoeffs[4]
    # This quartic's roots ARE the actual (nontrivial) eigenvalues of K.
    # We want them to have POSITIVE real part (K-stability convention).
    # Substitute z -> -w to flip to standard Hurwitz (negative real part)
    # form w^4+b1 w^3+b2 w^2+b3 w+b4, apply standard Routh-Hurwitz there.
    b1, b2, b3, b4 = sp.simplify(-a1), sp.simplify(a2), sp.simplify(-a3), sp.simplify(a4)
    print(f"  b1 (want >0) = {sp.factor(b1)}")
    print(f"  b3 (want >0) = {sp.factor(b3)}")
    print(f"  b4 (want >0) = {sp.factor(b4)}")
    H3 = sp.simplify(b1 * b2 * b3 - b3**2 - b1**2 * b4)
    print(f"  H3 = b1 b2 b3 - b3^2 - b1^2 b4 (want >0) = {sp.factor(H3)}")
    print()
