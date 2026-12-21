"""
For the 5 holdouts: is the Routh-Hurwitz system JOINTLY feasible anywhere on
the legal region?  Evaluated with EXACT rational arithmetic (Fraction) at
exact rational grid points, so no floating-point precision issue can appear
even at astronomically large t (which is where my earlier eigenvalue-based
grid silently produced garbage).

For degree 5, p(w)=w^5+e1w^4+e2w^3+e3w^2+e4w+e5 is Hurwitz  <=>
   e1,e2,e3,e4,e5 > 0  and  D2,D3,D4 > 0   (Hurwitz determinants).
We report, per grid point, which conditions fail; and per class the best
point (fewest failures / largest min normalised value).
"""
import numpy as np, sympy as sp
from fractions import Fraction as F
from itertools import combinations
from certs import Kmat, ek_list, hurwitz_minors

s, v = sp.symbols('s v', positive=True)
names = ['e1','e2','e3','e4','e5','D2','D3','D4']

def build(code):
    K = Kmat(code)
    e = ek_list(K)
    qs = list(e) + hurwitz_minors(e)
    out = []
    for q in qs:
        num, den = sp.fraction(sp.cancel(sp.together(q)))
        # den is s**k (positive on the region) -> use numerator only
        out.append(sp.Poly(sp.expand(num), s, v))
    return out

def ev(P, sv, vv):
    tot = F(0)
    for (a, b), c in zip(P.monoms(), P.coeffs()):
        tot += F(int(sp.Integer(sp.nsimplify(c)))) * sv**a * vv**b if c == int(c) \
               else F(sp.Rational(c).p, sp.Rational(c).q) * sv**a * vv**b
    return tot

grid_s = [F(1, 10**k) for k in range(0, 9)] + [F(j, 100) for j in range(1, 400, 7)] \
         + [F(j) for j in range(1, 60)] + [F(10)**k for k in range(2, 8)]
grid_v = [F(1, 10**k) for k in range(0, 9)] + [F(j, 100) for j in range(1, 400, 7)] \
         + [F(j) for j in range(1, 60)] + [F(10)**k for k in range(2, 10)]

for code in [int(c) for c in np.load('h5_holdout.npy')]:
    Ps = build(code)
    best = None
    feas = 0
    failcount = {nm: 0 for nm in names}
    tot = 0
    minfails = 99
    for sv in grid_s:
        for vv in grid_v:
            tot += 1
            vals = [ev(P, sv, vv) for P in Ps]
            bad = [names[i] for i, x in enumerate(vals) if x <= 0]
            if not bad:
                feas += 1
                if best is None:
                    best = (sv, vv, vals)
            for nm in bad:
                failcount[nm] += 1
            if len(bad) < minfails:
                minfails = len(bad); argmin = (sv, vv, bad)
    print(f"\n=== code {code} ===  grid points: {tot}")
    print(f"  jointly Hurwitz-feasible points: {feas}")
    print(f"  fewest simultaneous failures at any grid point: {minfails}  "
          f"(s={argmin[0]}, v={argmin[1]}, failing: {argmin[2]})")
    print(f"  per-condition failure counts: "
          + ", ".join(f"{k}:{100*w/tot:.0f}%" for k, w in failcount.items()))
    if feas:
        print(f"  *** JOINTLY FEASIBLE at s={best[0]}, v={best[1]} -> "
              f"beta={2+float(best[0])}, t={(1+float(best[1]))/float(best[0])}")
