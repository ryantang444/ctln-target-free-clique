"""
Does D4 > 0 anywhere on the legal region for the 5 holdouts?  (The Polya
search failing at k=40 hints that -D4 is NOT positive throughout.)
Direct hunt: fine log-log sweep + local refinement, in high precision.
If D4 > 0 somewhere, check whether ALL Hurwitz conditions hold there --
i.e. whether a genuine stable permitted full-support fixed point exists.
"""
import numpy as np, sympy as sp, mpmath as mp
from certs import Kmat, ek_list, hurwitz_minors

mp.mp.dps = 60
s, v = sp.symbols('s v', positive=True)
names = ['e1','e2','e3','e4','e5','D2','D3','D4']

for code in [int(c) for c in np.load('h5_holdout.npy')]:
    K = Kmat(code)
    e = ek_list(K)
    qs = list(e) + list(hurwitz_minors(e))
    fs = []
    for q in qs:
        num, den = sp.fraction(sp.cancel(sp.together(q)))
        fs.append(sp.lambdify((s, v), sp.expand(num), 'mpmath'))
    # fine log-log sweep
    S = [mp.mpf(10)**k for k in np.linspace(-12, 10, 300)]
    V = [mp.mpf(10)**k for k in np.linspace(-12, 12, 320)]
    bestD4 = (-mp.inf, None)
    feas = []
    for sv in S:
        for vv in V:
            d4 = fs[7](sv, vv)
            if d4 > bestD4[0]:
                bestD4 = (d4, (sv, vv))
            if d4 > 0:
                vals = [f(sv, vv) for f in fs]
                if all(x > 0 for x in vals):
                    feas.append((sv, vv, vals))
    sv, vv = bestD4[1]
    beta = 2 + sv; t = (1 + vv) / sv
    print(f"\n=== code {code} ===")
    print(f"  max D4 over 96000-point sweep = {mp.nstr(bestD4[0], 10)}  at "
          f"s={mp.nstr(sv,6)} v={mp.nstr(vv,6)}  (beta={mp.nstr(beta,8)}, t={mp.nstr(t,8)})")
    if bestD4[0] > 0:
        vals = [f(sv, vv) for f in fs]
        print("  conditions at that point:",
              {nm: ('+' if x > 0 else '-') for nm, x in zip(names, vals)})
    print(f"  points where ALL Hurwitz conditions hold: {len(feas)}")
    if feas:
        sv, vv, vals = feas[0]
        print(f"  *** JOINTLY FEASIBLE: beta={mp.nstr(2+sv,10)}, "
              f"t={mp.nstr((1+vv)/sv,10)}  -> candidate counterexample!")
