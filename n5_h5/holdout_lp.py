"""
The 5 h=5 classes that no SINGLE Hurwitz quantity certifies.

If Q_1..Q_m are all required to be > 0 for stability, then any nonnegative
combination  sum_k  c_k * (s^a v^b) * Q_k   (c_k >= 0, not all 0) is also
required to be > 0.  So if we can find such a combination all of whose
(s,v)-coefficients are <= 0, with at least one < 0, that is again a finite,
exact, hand-checkable instability certificate on the whole legal region.

Finding the c_k is a linear program.  We solve it in floating point, then
round to rationals and RE-VERIFY the certificate in exact arithmetic, so the
final witness does not depend on the LP's numerics at all.
"""
import numpy as np, sympy as sp, pickle
from itertools import combinations
from scipy.optimize import linprog
from certs import Kmat, ek_list, hurwitz_minors

s, v = sp.symbols('s v', positive=True)

def quantities(code):
    K = Kmat(code)
    e = ek_list(K)
    qs = [(f'e{i+1}', e[i]) for i in range(1, 5)]          # e2..e5
    qs += [(f'D{k}', q) for k, q in zip((2, 3, 4), hurwitz_minors(e))]
    out = []
    for nm, q in qs:
        num, den = sp.fraction(sp.cancel(sp.together(q)))
        out.append((nm, sp.Poly(sp.expand(num), s, v)))      # den = s^k > 0
    return out

MULT = [(0, 0), (1, 0), (0, 1), (2, 0), (1, 1), (0, 2), (3, 0), (0, 3)]

def find_cert(code, verbose=True):
    qs = quantities(code)
    terms = []            # (label, Poly)
    for nm, p in qs:
        for (a, b) in MULT:
            terms.append((f"s^{a} v^{b} * {nm}", sp.Poly(p.as_expr() * s**a * v**b, s, v)))
    # collect all monomials
    mons = sorted({m for _, p in terms for m in p.monoms()})
    A = np.zeros((len(mons), len(terms)))
    for j, (_, p) in enumerate(terms):
        d = dict(zip(p.monoms(), [float(c) for c in p.coeffs()]))
        for i, m in enumerate(mons):
            A[i, j] = d.get(m, 0.0)
    # want x >= 0, sum x = 1, A x <= -eps on at least one row, <= 0 on all.
    # maximize the (negative) margin: minimize  max_i (Ax)_i  -> LP with slack
    nT = len(terms)
    # vars: x (nT), z ; minimize z  s.t. A x - z <= 0 , sum x = 1, x>=0
    c = np.zeros(nT + 1); c[-1] = 1.0
    Aub = np.hstack([A, -np.ones((len(mons), 1))])
    bub = np.zeros(len(mons))
    Aeq = np.zeros((1, nT + 1)); Aeq[0, :nT] = 1.0
    beq = np.array([1.0])
    bnds = [(0, None)] * nT + [(None, None)]
    r = linprog(c, A_ub=Aub, b_ub=bub, A_eq=Aeq, b_eq=beq, bounds=bnds,
                method='highs')
    if not r.success or r.x[-1] > -1e-10:
        return None
    x = r.x[:nT]
    # round to rationals, keep only meaningful weights, re-verify EXACTLY
    keep = [(i, sp.nsimplify(sp.Rational(round(x[i] * 10**6), 10**6)))
            for i in range(nT) if x[i] > 1e-7]
    expr = 0
    for i, w in keep:
        expr += w * terms[i][1].as_expr()
    P = sp.Poly(sp.expand(expr), s, v)
    cs = P.coeffs()
    ok = all(c <= 0 for c in cs) and any(c < 0 for c in cs)
    if verbose:
        print(f"  combination ({len(keep)} terms):")
        for i, w in keep:
            print(f"      + {w} * [{terms[i][0]}]")
        print(f"  exact re-verification: all coefficients <= 0 ? {ok}")
    return (ok, [(terms[i][0], str(w)) for i, w in keep], sp.srepr(P.as_expr())) if ok else None

if __name__ == '__main__':
    hold = [int(c) for c in np.load('h5_holdout.npy')]
    res = {}
    for c in hold:
        print(f"\n=== class code {c} ===")
        r = find_cert(c)
        res[c] = r
        print("  CERTIFIED" if r else "  *** still no certificate ***")
    with open('holdout_lp.pkl', 'wb') as f:
        pickle.dump(res, f)
    print(f"\n{sum(1 for x in res.values() if x)}/{len(hold)} of the holdouts "
          f"certified by a nonnegative Hurwitz combination.")
