"""
Region-wise certificate for the remaining classes.

A complete proof does not need ONE quantity negative everywhere: it suffices
that the legal region is covered by finitely many pieces, on each of which
SOME Hurwitz-necessary quantity is <= 0.  (If on a piece Q <= 0 and
stability requires Q > 0, no point of that piece is stable.)

So: cover the legal region by the four infinity-charts
   A s>=1,v>=1   B s>=1,v<=1   C s<=1,v>=1   D s<=1,v<=1
(s = beta-2, v = t(beta-2)-1), and on each chart try to certify -Q > 0 for
EVERY Q in {e2,e3,e4,e5,D2,D3,D4}, using factorisation / Polya / sector
splitting.  One success per chart finishes that chart.
"""
import numpy as np, sympy as sp, pickle
from certs import Kmat, ek_list, hurwitz_minors
from certify_pos import certify, factor_cert, polya_cert

s, v, a, b = sp.symbols('s v a b', positive=True)
NAMES = ['e2', 'e3', 'e4', 'e5', 'D2', 'D3', 'D4']

def quants(code):
    K = Kmat(code); e = ek_list(K)
    qs = [e[1], e[2], e[3], e[4]] + list(hurwitz_minors(e))
    out = []
    for q in qs:
        num, _ = sp.fraction(sp.cancel(sp.together(q)))
        out.append(sp.expand(-num))          # want this > 0  => Q < 0
    return out

def chartify(f):
    P = sp.Poly(sp.expand(f), s, v); ds, dv = P.degree(s), P.degree(v)
    return {
        'A s>=1,v>=1': sp.expand(f.subs({s: 1 + a, v: 1 + b})),
        'B s>=1,v<=1': sp.expand(sp.simplify(f.subs({s: 1 + a, v: 1/(1 + b)}) * (1 + b)**dv)),
        'C s<=1,v>=1': sp.expand(sp.simplify(f.subs({s: 1/(1 + a), v: 1 + b}) * (1 + a)**ds)),
        'D s<=1,v<=1': sp.expand(sp.simplify(f.subs({s: 1/(1 + a), v: 1/(1 + b)})
                                             * (1 + a)**ds * (1 + b)**dv)),
    }

codes = [int(c) for c in np.load('h5_holdout.npy')]
res = {}
for code in codes:
    print(f"\n================ code {code} ================", flush=True)
    fs = quants(code)
    # whole-quadrant shortcut
    done = None
    for nm, f in zip(NAMES, fs):
        c = factor_cert(f, (s, v))
        if c:
            done = (nm, 'factorisation', c); break
        k = polya_cert(f, (s, v), kmax=25)
        if k is not None:
            done = (nm, f'Polya k={k}', None); break
    if done:
        print(f"  WHOLE legal region: {done[0]} <= 0  via {done[1]}")
        if done[2]:
            for d in done[2]: print(f"      {d}")
        res[code] = {'whole': done[0]}
        continue
    charts_ok = {}
    for cname in ['A s>=1,v>=1', 'B s>=1,v<=1', 'C s<=1,v>=1', 'D s<=1,v<=1']:
        hit = None
        for nm, f in zip(NAMES, fs):
            g = chartify(f)[cname]
            t = certify(g, (a, b), 0, cname)
            if t is not None:
                hit = (nm, t); break
        charts_ok[cname] = hit
        print(f"  chart {cname}: " + (f"{hit[0]} <= 0  via {hit[1]['via']}"
                                      if hit else "*** no quantity certified ***"),
              flush=True)
    res[code] = charts_ok
    print("  ==>", "CERTIFIED (region-wise)" if all(charts_ok.values()) else "still open")

pickle.dump(res, open('last3b.pkl', 'wb'))
ok = sum(1 for r in res.values() if 'whole' in r or all(r.values()))
print(f"\n{ok}/{len(codes)} holdouts closed.")
