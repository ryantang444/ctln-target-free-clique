"""
Attempt a COMPLETE closed-form resolution of h=3 (all L in {4,5,6}, i.e.
every 3-node nonisolated pattern that is NOT the bare L=3 cycle already
handled exactly in h2_and_cycle.py), for m=5 (2 hub/isolated vertices).

Strategy: enumerate all 2^6=64 directed patterns on 3 labeled nodes,
reduce to isomorphism classes (up to relabeling the 3 nodes), build the
EXACT 5x5 symbolic K = I + beta*N + t*J for each representative, extract
the characteristic polynomial, and determine the exact (closed-form)
Routh-Hurwitz stability region in (beta,t); check whether it intersects
the legal region beta>2, t>0, t(beta-2)>1.

Since the overall matrix factors as det(zI+K) = (z+1)^{r-1} p(z) with
r=2 isolated vertices here (hub vertices), p(z) has degree h+1=4: a
QUARTIC. The exact Routh-Hurwitz conditions for a monic quartic
z^4+a1 z^3+a2 z^2+a3 z+a4 (all roots positive real part, matching this
paper's "stable" convention) are:
    a1>0, a3>0, a4>0,  and  a1*a2*a3 > a3^2 + a1^2*a4.
"""
import sympy as sp
import itertools

beta, t, z = sp.symbols('beta t z', positive=True)
n = 5

def build_K(local_pattern):
    """local_pattern: dict{(i,j): 0/1} for i,j in {0,1,2}, i!=j -- the
    nonedge matrix restricted to the 3 nonisolated indices. Indices 3,4
    are hub (isolated in N)."""
    N = sp.zeros(n, n)
    for (i, j), v in local_pattern.items():
        N[i, j] = v
    K = sp.eye(n) + beta * N + t * sp.ones(n, n)
    return K

def canonical_form(pattern):
    """Return a canonical representative (as a sorted tuple) over all
    permutations of {0,1,2}, for isomorphism-class deduplication."""
    best = None
    for perm in itertools.permutations(range(3)):
        relabeled = tuple(sorted(
            (perm[i], perm[j], v) for (i, j), v in pattern.items()
        ))
        if best is None or relabeled < best:
            best = relabeled
    return best

# enumerate all 2^6 patterns on the 6 ordered pairs among {0,1,2}
pairs = [(i, j) for i in range(3) for j in range(3) if i != j]
seen_canon = {}
for bits in itertools.product([0, 1], repeat=6):
    pattern = {pairs[k]: bits[k] for k in range(6)}
    L = sum(bits)
    if L < 4:
        continue  # L=3 (cycle, handled exactly already) or L<3 (excluded by L>=h+1=4)
    c = canonical_form(pattern)
    if c not in seen_canon:
        seen_canon[c] = pattern

print(f"Number of isomorphism classes with L in {{4,5,6}}: {len(seen_canon)}")

def quartic_routh_hurwitz_region(a1, a2, a3, a4):
    """Return the list of exact inequalities (as sympy Relational / Expr>0)
    that together are necessary AND sufficient for a monic quartic with
    these (real, beta/t-dependent) coefficients to be Hurwitz-stable in
    the 'positive real part' convention."""
    H1 = a1
    H3 = a1*a2*a3 - a3**2 - a1**2*a4
    return [sp.simplify(a1), sp.simplify(a3), sp.simplify(a4), sp.simplify(H3)]

results = []
for idx, (canon, pattern) in enumerate(seen_canon.items()):
    K = build_K(pattern)
    # factor out (z+1)^{r-1} = (z+1)^1 automatically: compute full charpoly,
    # then divide by (z+1) -- but simplest is to just get the FULL 5x5
    # charpoly directly (correct regardless of factorization), then read
    # off a1..a4 is not directly meaningful for a degree-5 poly, so instead
    # restrict to the h=3 principal block info differently: directly use
    # the 3x3 "active" submatrix structure is NOT simply K restricted,
    # because stability of the FULL K is what we actually need (not just
    # the 3x3 block) -- the correct object is the FULL 5x5 char poly.
    charpoly = sp.Poly(K.charpoly(z).as_expr(), z)
    coeffs = charpoly.all_coeffs()  # degree 5, 6 coefficients, leading=1
    results.append((canon, pattern, coeffs))

print(f"Computed {len(results)} exact 5x5 characteristic polynomials.")
print("Saving symbolic data for next-stage Routh-Hurwitz analysis...")

import pickle
with open('h3_charpolys.pkl', 'wb') as f:
    pickle.dump([(canon, pattern, [str(c) for c in coeffs]) for canon, pattern, coeffs in results], f)
print("done.")
