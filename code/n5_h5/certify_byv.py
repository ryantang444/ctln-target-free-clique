"""
A fourth primitive, and the one that finishes the job.

Write  f(s,v) = sum_{j=0}^{dv} a_j(s) v^j.   If every a_j(s) > 0 for all
s > 0, then f(s,v) > 0 for all s,v > 0 -- immediately.  And "a_j(s) > 0 on
s>0" is a ONE-VARIABLE polynomial positivity question, which is exactly
decidable: count the real roots of a_j in (0, inf) with Sturm's theorem and
check the sign at one point.  No Polya, no sampling, no sign condition on
coefficients, so the unbalanced degrees (deg_s = 14 vs deg_v = 4) that block
Polya are irrelevant here.

Applied to  f = -D4num  for the five h=5 classes that no single
all-nonpositive-coefficient certificate closed.
"""
import numpy as np, sympy as sp
from certs import Kmat, ek_list, hurwitz_minors

s, v = sp.symbols('s v', positive=True)
S = sp.Symbol('S', real=True)

def pos_on_positive_axis(p):
    """exact: is p(S) > 0 for every S > 0 ?  (Sturm root count on (0,inf))"""
    P = sp.Poly(p, S)
    if P.is_zero:
        return False, "identically zero"
    # roots in (0, inf): use sympy's exact real root isolation
    rs = [r for r in sp.Poly(P, S).real_roots()]
    posroots = [r for r in rs if sp.sign(r) > 0]
    if posroots:
        return False, f"has {len(posroots)} root(s) in (0,inf): " \
                      f"{[float(r.evalf()) for r in posroots[:4]]}"
    # no roots in (0,inf) -> constant sign there; test at S=1
    val = P.eval(sp.Integer(1))
    return (val > 0), f"no roots in (0,inf), p(1) = {val}"

res = {}
for code in [int(c) for c in np.load('h5_holdout.npy')]:
    K = Kmat(code); e = ek_list(K)
    num, _ = sp.fraction(sp.cancel(sp.together(hurwitz_minors(e)[2])))
    f = sp.expand(-num)
    P = sp.Poly(f, v)
    print(f"\n================ code {code} ================")
    ok = True
    for j in range(P.degree() + 1):
        aj = sp.expand(P.nth(j).subs(s, S)) if hasattr(P, 'nth') else None
        aj = sp.expand(sp.Poly(f, v).coeff_monomial(v**j) if j > 0 else
                       sp.Poly(f, v).coeff_monomial(1))
        aj = sp.expand(aj.subs(s, S))
        if aj == 0:
            print(f"  a_{j}(s) = 0   (absent)")
            continue
        good, why = pos_on_positive_axis(aj)
        print(f"  a_{j}(s): {'POSITIVE on s>0' if good else 'NOT positive'}  -- {why}")
        if not good:
            ok = False
    res[code] = ok
    print("  ==> " + ("CERTIFIED: -D4num > 0 on the whole legal region, so D4 < 0 "
                      "everywhere and K is never stable."
                      if ok else "this primitive does not close it"))
print(f"\n{sum(res.values())}/5 closed by the coefficient-wise primitive.")
print("closed:", [k for k, x in res.items() if x])
print("open  :", [k for k, x in res.items() if not x])
