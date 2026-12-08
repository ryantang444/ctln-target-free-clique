"""
-D4num is >= 0 but VANISHES on a curve inside the legal region (the point
where the characteristic polynomial's quartic factor becomes even in z, i.e.
the eigenvalues form a quartet +-a +- b i symmetric about the imaginary
axis).  A real polynomial that is >= 0 and vanishes on a curve must vanish
to even order along it, so -D4num cannot be squarefree: it has to be
  -D4num = (repeated factor)^2 * (nonnegative remainder).
That is exactly the shape of the certificate that closed code 70118.  Find
it: factor over Q, and compute gcd(f, df/ds, df/dv) to expose the curve.
"""
import sympy as sp
from certs import Kmat, ek_list, hurwitz_minors
s, v = sp.symbols('s v', positive=True)

for code in (74883, 76900, 70118):
    K = Kmat(code); e = ek_list(K)
    num, _ = sp.fraction(sp.cancel(sp.together(hurwitz_minors(e)[2])))
    f = sp.expand(-num)
    print(f"\n================ code {code} ================")
    cont, facs = sp.factor_list(f)
    print(f"  content = {cont}")
    for g, m in facs:
        print(f"  factor (multiplicity {m}), degree {sp.Poly(g, s, v).total_degree()}:")
        print(f"      {sp.factor(g)}")
    # the singular locus / repeated part
    gs = sp.gcd(sp.Poly(f, s, v), sp.Poly(sp.diff(f, s), s, v))
    gv = sp.gcd(sp.Poly(f, s, v), sp.Poly(sp.diff(f, v), s, v))
    g = sp.gcd(gs, gv)
    print(f"  gcd(f, f_s, f_v) = {sp.factor(g.as_expr())}")
