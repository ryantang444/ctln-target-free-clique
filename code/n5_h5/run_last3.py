import numpy as np, sympy as sp, pickle
from certs import Kmat, ek_list, hurwitz_minors
from certify_pos import certify_quadrant
s, v = sp.symbols('s v', positive=True)
res = {}
for code in [int(c) for c in np.load('h5_holdout.npy')]:
    K = Kmat(code); e = ek_list(K)
    num, _ = sp.fraction(sp.cancel(sp.together(hurwitz_minors(e)[2])))
    f = sp.expand(-num)
    print(f"\n================ code {code} ================", flush=True)
    r = certify_quadrant(f, s, v)
    if 'whole_quadrant' in r:
        print("  CERTIFIED on the whole quadrant at once:", r['whole_quadrant'])
        res[code] = True
    else:
        ok = all(x is not None for x in r.values())
        for nm, x in r.items():
            def show(t, ind=4):
                if t is None: return " " * ind + "FAILED"
                out = " " * ind + f"{t['label']}: {t['via']}"
                for c in t.get('children', []):
                    out += "\n" + show(c, ind + 3)
                return out
            print(f"  chart {nm}:")
            print(show(x))
        print("  ==>", "CERTIFIED: D4 < 0 on the entire legal region" if ok
              else "still open")
        res[code] = ok
pickle.dump(res, open('last3.pkl', 'wb'))
print(f"\n{sum(res.values())}/5 holdouts closed.")
