"""
Verification script for: "A genuine CTLN with a stable non-minimal fixed point."

This script is self-contained (only needs sympy) and reproduces every exact
numerical claim made in WRITEUP.md. Run with: python3 verify.py

Model (Curto-Geneson-Morrison CTLN, see Curto-Geneson-Morrison 2024 and
Geneson 2026): for a simple directed graph G on n nodes and parameters
eps, delta, theta with theta>0, delta>0, 0<eps<delta/(1+delta),

    W_ij = 0              if i=j
         = -1+eps         if j->i in G
         = -1-delta       if j not-> i in G      (i != j)

    dx/dt = -x + [Wx + theta*1]_+

A support sigma solves the fixed-point equations iff
    (I-W_sigma) x_sigma = theta*1 has a strictly positive solution, and
    theta + (W x_sigma)_k <= 0 for every k not in sigma.
A fixed point is stable iff every eigenvalue of (-I+W_sigma) has negative
real part. A stable fixed point is "minimal" iff no proper subset of its
support is itself a fixed-point support (stable or not).
"""
import itertools
import sympy as sp

n = 6

# The six-neuron graph from Jesse Geneson, "A six-neuron counterexample to
# the target-free clique conjecture" (arXiv:2607.21396), Theorem 3.2.
# N is the "nonedge matrix": N[a,b] = 1 iff there is NO edge b->a (a != b).
N = sp.Matrix([
    [0, 0, 0, 0, 1, 1],
    [0, 0, 0, 0, 0, 1],
    [0, 0, 0, 0, 0, 1],
    [1, 1, 0, 0, 1, 0],
    [0, 0, 1, 1, 0, 0],
    [0, 0, 0, 1, 1, 0],
])

# Recover the adjacency matrix: A[i,j] = 1 means edge i->j exists.
A = sp.zeros(n, n)
for i in range(n):
    for j in range(n):
        if i != j:
            A[i, j] = 1 - N[j, i]


def build_W(eps, delta):
    W = sp.zeros(n, n)
    for i in range(n):
        for j in range(n):
            if i == j:
                continue
            W[i, j] = (-1 + eps) if A[j, i] == 1 else (-1 - delta)
    return W


def solve_support(W, theta, sigma):
    idx = sorted(sigma)
    M = sp.eye(len(idx)) - W[idx, idx]
    x = M.solve(sp.Matrix([theta] * len(idx)))
    return x, idx


def check_fixed_point(W, theta, sigma):
    """Returns (is_fixed_point, x*, off-neuron margins) with exact rationals."""
    x, idx = solve_support(W, theta, sigma)
    x = [sp.nsimplify(v) for v in x]
    pos_ok = all(v > 0 for v in x)
    margins = {}
    for k in range(n):
        if k in sigma:
            continue
        inp = theta + sum(W[k, idx[a]] * x[a] for a in range(len(idx)))
        margins[k] = sp.nsimplify(inp)
    off_ok = all(v < 0 for v in margins.values())
    return (pos_ok and off_ok), x, margins


def routh_hurwitz_stable(J):
    """Exact Routh-Hurwitz test: True iff every eigenvalue of J has
    negative real part. No floating point is used anywhere."""
    charpoly = J.charpoly()  # det(x I - J)
    coeffs = [sp.nsimplify(c) for c in charpoly.all_coeffs()]
    deg = len(coeffs) - 1
    row0 = coeffs[0::2]
    row1 = list(coeffs[1::2]) + [sp.Integer(0)] * (len(row0) - len(coeffs[1::2]))
    rows = [row0, row1]
    for _ in range(2, deg + 1):
        prev1, prev2 = rows[-1], rows[-2]
        if all(v == 0 for v in prev1):
            return None  # degenerate (not encountered in this script)
        newrow = []
        for i in range(1, len(prev2)):
            c_i = prev2[i]
            b_i = prev1[i] if i < len(prev1) else sp.Integer(0)
            newrow.append(sp.nsimplify((prev1[0] * c_i - prev2[0] * b_i) / prev1[0]))
        newrow.append(sp.Integer(0))
        rows.append(newrow)
    first_col = [r[0] for r in rows]
    return all(sp.nsimplify(v) > 0 for v in first_col)


def nondegenerate(W, upto=None):
    """Check every principal minor (I-W)_rho is invertible and every
    uniform-input column-replacement determinant is nonzero, for all
    nonempty rho subset of [n] (the formal CTLN nondegeneracy condition)."""
    bad = []
    rng = range(1, n + 1) if upto is None else upto
    for r in rng:
        for combo in itertools.combinations(range(n), r):
            idx = list(combo)
            M = sp.eye(r) - W[idx, idx]
            if sp.nsimplify(M.det()) == 0:
                bad.append((combo, "singular principal minor"))
                continue
            for col in range(r):
                M2 = M.copy()
                M2[:, col] = sp.ones(r, 1)
                if sp.nsimplify(M2.det()) == 0:
                    bad.append((combo, f"zero column-replacement det (col {col})"))
    return bad


def pretty(sigma):
    return sorted(s + 1 for s in sigma)


def section(title):
    print("\n" + "=" * 70)
    print(title)
    print("=" * 70)


if __name__ == "__main__":
    section("1. Graph structure")
    edges = [(i, j) for i in range(n) for j in range(n) if i != j and A[i, j] == 1]
    bidir = sorted({tuple(sorted(e)) for e in edges if (e[1], e[0]) in edges})
    onedir = sorted(e for e in edges if (e[1], e[0]) not in edges)
    print("Bidirectional pairs:", [(a + 1, b + 1) for a, b in bidir])
    print("One-directional edges:", [(a + 1, b + 1) for a, b in onedir])
    clique123 = {0, 1, 2}
    is_clique = all(A[i, j] == 1 and A[j, i] == 1 for i in clique123 for j in clique123 if i != j)
    tgts = [k + 1 for k in range(n) if k not in clique123 and all(A[i, k] == 1 for i in clique123)]
    print(f"{{1,2,3}} is a clique: {is_clique}; its targets: {tgts}  (so {{1,2,3}} is NOT target-free)")

    section("2. Parameters and legality")
    eps = sp.Rational(1, 100)
    delta = sp.Rational(29, 2500)
    theta = sp.Integer(1)
    print(f"eps = {eps}, delta = {delta}, theta = {theta}")
    legal = delta > 0 and 0 < eps < delta / (1 + delta)
    print("Legal CTLN range (theta>0, delta>0, 0<eps<delta/(1+delta)):", legal)
    W = build_W(eps, delta)

    section("3. Nondegeneracy (every principal minor and column-replacement det nonzero)")
    bad = nondegenerate(W)
    print(f"Checked all {2**n - 1} nonempty subsets x their column replacements.")
    print("Degeneracies found:", len(bad))
    assert not bad
    print("=> NONDEGENERATE")

    section("4. Fixed points and exact stability certificates")
    full = set(range(n))
    witness_a = {1, 2, 4, 5}   # {2,3,5,6}
    witness_b = {1, 2, 3, 4, 5}  # {2,3,4,5,6}
    results = {}
    for sigma, label in [(full, "FULL SUPPORT {1,2,3,4,5,6}"),
                          (witness_a, "subset {2,3,5,6}"),
                          (witness_b, "subset {2,3,4,5,6}")]:
        isfp, x, margins = check_fixed_point(W, theta, sigma)
        idx = sorted(sigma)
        J = -sp.eye(len(idx)) + W[idx, idx]
        stable = routh_hurwitz_stable(J)
        print(f"\n{label}:")
        print(f"  is a fixed point: {isfp}")
        print(f"  x* = {x}")
        print(f"  off-neuron margins = {{{', '.join(f'{k+1}: {v}' for k, v in margins.items())}}}")
        print(f"  stable (exact Routh-Hurwitz): {stable}")
        results[label] = (isfp, stable)
        assert isfp

    assert results["FULL SUPPORT {1,2,3,4,5,6}"][1] is True
    assert results["subset {2,3,5,6}"][1] is False
    assert results["subset {2,3,4,5,6}"][1] is False

    section("5. Minimality scan over ALL 62 proper nonempty subsets of the full support")
    nested = []
    for r in range(1, n):
        for combo in itertools.combinations(range(n), r):
            sigma = set(combo)
            isfp, x, margins = check_fixed_point(W, theta, sigma)
            if isfp:
                nested.append(pretty(sigma))
    print("Proper nonempty subsets that are ALSO fixed-point supports:", nested)
    assert nested == [[2, 3, 5, 6], [2, 3, 4, 5, 6]]

    section("RESULT")
    print("The full support is a STABLE fixed point of a legal, nondegenerate CTLN,")
    print("and it properly contains two other fixed-point supports.")
    print("=> This CTLN has a stable, NON-MINIMAL fixed point.  QED (computationally).")

    section("6. Robustness across the legal parameter range (delta = 29/25 * eps)")
    for num, den in [(1, 20), (1, 50), (1, 100), (1, 500), (1, 1000), (1, 20000)]:
        e = sp.Rational(num, den)
        d = sp.Rational(29, 25) * e
        Wd = build_W(e, d)
        idxf = sorted(full)
        Jf = -sp.eye(n) + Wd[idxf, idxf]
        stable_f = routh_hurwitz_stable(Jf)
        isfp_a, _, _ = check_fixed_point(Wd, theta, witness_a)
        isfp_b, _, _ = check_fixed_point(Wd, theta, witness_b)
        print(f"  eps={float(e):<10.6f} full-support stable={str(stable_f):<5} "
              f"witnesses present={isfp_a and isfp_b}")
