"""
Closing the last 5 h=5 classes with a POLYA-type certificate.

For each holdout, the exact probe shows the 4th Hurwitz determinant D4 is
negative at every one of 17423 exact rational grid points.  Its (s,v)
expansion has mixed signs, so "all coefficients <= 0" does not fire
directly.  But if -D4 > 0 on the whole open positive quadrant, Polya's
theorem says that for some k

        (1 + s + v)^k * ( -D4(s,v) )

has ALL coefficients >= 0.  That is again a finite, exact, hand-checkable
certificate: a polynomial identity plus a coefficient-sign check, valid on
the entire legal region at once.  We search for the smallest such k.

(Note -D4 is used as the numerator after clearing the positive power of s
that the substitution t=(1+v)/s introduces.)
"""
import numpy as np, sympy as sp, pickle
from certs import Kmat, ek_list, hurwitz_minors

s, v = sp.symbols('s v', positive=True)
res = {}
for code in [int(c) for c in np.load('h5_holdout.npy')]:
    K = Kmat(code)
    e = ek_list(K)
    D2, D3, D4 = hurwitz_minors(e)
    num, den = sp.fraction(sp.cancel(sp.together(D4)))
    P = sp.Poly(sp.expand(-num), s, v)          # want P >= 0, i.e. D4 <= 0
    found = None
    for k in range(0, 41):
        Q = sp.Poly(sp.expand((1 + s + v)**k * P.as_expr()), s, v)
        cs = Q.coeffs()
        if all(c >= 0 for c in cs) and any(c > 0 for c in cs):
            found = (k, Q)
            break
    print(f"\n=== code {code} ===")
    print(f"  deg(-D4 numerator) = {P.total_degree()},  #terms = {len(P.coeffs())}")
    if found:
        k, Q = found
        print(f"  *** CERTIFICATE: (1+s+v)^{k} * (-D4num) has all {len(Q.coeffs())} "
              f"coefficients >= 0  ==>  D4 <= 0 on the whole legal region.")
        # is it strictly negative in the interior? check it is not identically 0
        print(f"  -D4num factored: {sp.factor(P.as_expr())}")
        res[code] = ('polya', k, sp.srepr(P.as_expr()))
    else:
        neg = [(m, c) for m, c in zip(P.monoms(), P.coeffs()) if c < 0]
        print(f"  no Polya certificate up to k=40.  negative coefficients remaining: "
              f"{len(neg)} e.g. {neg[:4]}")
        res[code] = (None, None, sp.srepr(P.as_expr()))

with open('holdout_polya.pkl', 'wb') as f:
    pickle.dump(res, f)
print(f"\n{sum(1 for x in res.values() if x[0])}/5 holdouts closed by a Polya certificate.")
