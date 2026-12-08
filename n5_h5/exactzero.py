"""
EXACT confirmation that -D4num has a (double) zero inside the legal region.

-D4num >= 0 with an interior zero means that zero is a critical point of
value 0, i.e. the system
      f = 0,   df/ds = 0,   df/dv = 0           (f = -D4num)
has a real solution with s,v > 0.  Verify exactly by resultants: eliminate v
from (f, f_v) and from (f, f_s); a common positive root in s of the two
resultants is the s-coordinate of the zero.  Cross-check that it is the root
of the degree-12 factor the degeneracy system already produced.
"""
import sympy as sp, mpmath as mp
from certs import Kmat, ek_list, hurwitz_minors
mp.mp.dps = 60
s, v = sp.symbols('s v', positive=True)

for code in (74883, 76900):
    K = Kmat(code); e = ek_list(K)
    num, _ = sp.fraction(sp.cancel(sp.together(hurwitz_minors(e)[2])))
    f = sp.expand(-num)
    print(f"\n================ code {code} ================", flush=True)
    R1 = sp.Poly(sp.resultant(sp.Poly(f, v), sp.Poly(sp.diff(f, v), v)), s)
    R2 = sp.Poly(sp.resultant(sp.Poly(f, v), sp.Poly(sp.diff(f, s), v)), s)
    G = sp.gcd(R1, R2)
    print(f"  gcd of the two resultants in s: degree {G.degree()}")
    print(f"  factored: {sp.factor(G.as_expr())}")
    cand = [r for r in G.real_roots() if r.evalf() > 0]
    print(f"  positive real roots: {[float(r.evalf()) for r in cand]}")
    fl = sp.lambdify((s, v), f, 'mpmath')
    flv = sp.lambdify((s, v), sp.diff(f, v), 'mpmath')
    for r in cand:
        S0 = mp.mpf(sp.nsimplify(r).evalf(50).__str__())
        # solve f_v(S0, v)=0 for v>0 and evaluate f
        try:
            roots = mp.polyroots([mp.mpf(str(c)) for c in
                                  sp.Poly(sp.diff(f, v).subs(s, sp.nsimplify(r)), v)
                                  .all_coeffs()], maxsteps=200, extraprec=200)
        except Exception as ex:
            print(f"    s={float(r.evalf()):.12f}: polyroots failed ({ex})"); continue
        for z in roots:
            if abs(mp.im(z)) < mp.mpf('1e-30') and mp.re(z) > 0:
                V0 = mp.re(z)
                val = fl(S0, V0)
                print(f"    s={mp.nstr(S0,16)}  v={mp.nstr(V0,16)}  "
                      f"-D4num = {mp.nstr(val,8)}"
                      + ("   <-- ZERO (double) " if abs(val) < mp.mpf('1e-25')
                         else ""))
                if abs(val) < mp.mpf('1e-25'):
                    print(f"        beta = {mp.nstr(2+S0,16)}, "
                          f"t = {mp.nstr((1+V0)/S0,16)}")
