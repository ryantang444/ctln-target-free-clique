"""
Why Polya fails: examine the TOP-DEGREE FORM of -D4num.
Write -D4num = sum_d (homogeneous part of degree d).  Polya needs the top
form T to be > 0 on {s,v>=0}\{0}.  Set v = rho*s: T(s, rho s) = s^D * T(1,rho).
So the question is the sign of the one-variable polynomial T(1,rho) on rho>=0
(plus the s-only direction rho=inf).
If T(1,rho) < 0 for some rho>0, then -D4 -> -inf along v = rho*s, i.e.
D4 > 0 far out along that ray -- a region the earlier sweep could have
missed, and a place a genuine counterexample could hide.
"""
import numpy as np, sympy as sp
from certs import Kmat, ek_list, hurwitz_minors

s, v, rho = sp.symbols('s v rho', positive=True)
for code in [int(c) for c in np.load('h5_holdout.npy')]:
    K = Kmat(code); e = ek_list(K)
    D4 = hurwitz_minors(e)[2]
    num, den = sp.fraction(sp.cancel(sp.together(D4)))
    P = sp.Poly(sp.expand(-num), s, v)
    D = P.total_degree()
    top = sum(c * s**a * v**b for (a, b), c in zip(P.monoms(), P.coeffs()) if a + b == D)
    T1 = sp.Poly(sp.expand(top.subs({s: 1, v: rho})), rho)
    print(f"\n=== code {code} ===  deg={D}")
    print(f"  top form T(s,v) = {sp.factor(top)}")
    print(f"  T(1,rho) = {sp.factor(T1.as_expr())}")
    rr = [r for r in sp.Poly(T1, rho).real_roots()]
    pos = [r for r in rr if r.evalf() > 0]
    print(f"  positive real roots of T(1,rho): {[float(r.evalf()) for r in pos]}")
    # sample sign
    sgn = [(q, int(sp.sign(T1.eval(sp.Rational(q))))) for q in
           ('1/1000','1/10','1/2','1','2','10','1000')]
    print(f"  sign of T(1,rho) at rho = {sgn}")
    if any(x[1] < 0 for x in sgn):
        print("  >>> top form NEGATIVE somewhere on rho>0: D4 > 0 far out along "
              "v ~ rho*s.  MUST probe that region.")
    else:
        print("  >>> top form nonnegative on rho>0 (Polya blocked by a ZERO of the "
              "top form, not by a sign change).")
