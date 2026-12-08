"""
Closing the last 5 h=5 classes: a MULTI-CHART Polya certificate for D4 <= 0.

-D4num(s,v) is > 0 on the open quadrant for all five classes, but Polya's
theorem is blocked because its top-degree form vanishes somewhere on the
closed simplex: along v -> infinity (top form = c*s^D) for four of them, and
along the ray v = 4s (top form = 2 s^7 (4s-v)^2 (4s+11v)) for code 70118.

Fix: cover the quadrant by charts in each of which the bad direction is
pushed to a coordinate axis, and run Polya chart by chart.  Charts used
(each is the full positive orthant in its own coordinates, and their union
is exactly s,v>0):

    A : s>=1, v>=1      s = 1+a,  v = 1+b
    B : s>=1, v<=1      s = 1+a,  v = 1/(1+b)   [times (1+b)^degv]
    C : s<=1, v>=1      s = 1/(1+a), v = 1+b    [times (1+a)^degs]
    D : s<=1, v<=1      s = 1/(1+a), v = 1/(1+b)

If in every chart some Polya power k makes all coefficients >= 0 (and the
polynomial is not identically zero), then -D4num > 0 on the whole quadrant,
hence D4 < 0 on the whole legal region, hence no stable fixed point -- an
exact, finite, hand-checkable certificate.
"""
import numpy as np, sympy as sp, pickle
from certs import Kmat, ek_list, hurwitz_minors

s, v, a, b = sp.symbols('s v a b', positive=True)
KMAX = 60

def polya(expr, xs, kmax=KMAX):
    """smallest k with all coefficients of (1+sum xs)^k * expr nonnegative"""
    P0 = sp.Poly(sp.expand(expr), *xs)
    if P0.is_zero:
        return None
    base = 1 + sum(xs)
    for k in range(kmax + 1):
        P = sp.Poly(sp.expand(base**k * P0.as_expr()), *xs)
        cs = P.coeffs()
        if all(c >= 0 for c in cs) and any(c > 0 for c in cs):
            return k
    return None

def charts(f):
    """return the four chart polynomials (all must be >0 on a,b>0)"""
    F = sp.Poly(sp.expand(f), s, v)
    ds = F.degree(s); dv = F.degree(v)
    A = sp.expand(f.subs({s: 1 + a, v: 1 + b}))
    B = sp.expand(sp.simplify(f.subs({s: 1 + a, v: 1 / (1 + b)}) * (1 + b)**dv))
    C = sp.expand(sp.simplify(f.subs({s: 1 / (1 + a), v: 1 + b}) * (1 + a)**ds))
    D = sp.expand(sp.simplify(f.subs({s: 1 / (1 + a), v: 1 / (1 + b)})
                              * (1 + a)**ds * (1 + b)**dv))
    return {'A(s>=1,v>=1)': A, 'B(s>=1,v<=1)': B,
            'C(s<=1,v>=1)': C, 'D(s<=1,v<=1)': D}

res = {}
for code in [int(c) for c in np.load('h5_holdout.npy')]:
    K = Kmat(code); e = ek_list(K)
    D4 = hurwitz_minors(e)[2]
    num, den = sp.fraction(sp.cancel(sp.together(D4)))
    f = sp.expand(-num)                     # want f > 0 on s,v>0
    print(f"\n=== code {code} ===")
    ok = {}
    for nm, g in charts(f).items():
        k = polya(g, (a, b))
        ok[nm] = k
        print(f"  chart {nm:16s} -> Polya k = {k}"
              + ("" if k is not None else "   *** FAILED ***"))
    allok = all(k is not None for k in ok.values())
    res[code] = ok
    print("  ==> " + ("D4 < 0 on the ENTIRE legal region: CERTIFIED"
                      if allok else "not yet certified"))

with open('holdout_charts.pkl', 'wb') as f_:
    pickle.dump(res, f_)
n_ok = sum(1 for v_ in res.values() if all(k is not None for k in v_.values()))
print(f"\n{n_ok}/5 holdouts CLOSED by the four-chart Polya certificate.")
