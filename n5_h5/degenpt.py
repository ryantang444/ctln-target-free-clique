"""
Is the zero of -D4num EXACT?

If the characteristic polynomial of K factors as (w+r)(w^4 + A w^2 + B) -- a
real root plus an EVEN quartic -- then e3 = e1 e2 and e5 = e1 e4, and both
D2 and D4 vanish identically.  That is two equations in the two unknowns
(s,v), so it has isolated solutions.  Solve the system EXACTLY by
resultants and test whether a real solution lies in the legal region s,v>0.

If yes: -D4num has a genuine zero of even order there, D4 = 0 at that point,
and since Hurwitz needs D4 > 0 STRICTLY, the point is still unstable (and
indeed the quartic w^4+Aw^2+B always has a root pair symmetric about the
imaginary axis, so such a K is never stable).  This also explains, exactly,
why no coefficient-sign / Polya certificate can exist for these two graphs:
they certify strict positivity, and -D4num only has nonnegativity-with-a-
touching-zero.
"""
import sympy as sp
from certs import Kmat, ek_list, hurwitz_minors
s, v = sp.symbols('s v', positive=True)

for code in (74883, 76900):
    K = Kmat(code); e = ek_list(K)
    n1, n2, n3, n4, n5 = [sp.fraction(sp.cancel(sp.together(q)))[0] for q in e]
    d1, d2, d3, d4, d5 = [sp.fraction(sp.cancel(sp.together(q)))[1] for q in e]
    # e3 - e1*e2 = 0  and  e5 - e1*e4 = 0, cleared of denominators
    E1 = sp.expand(sp.numer(sp.together(e[2] - e[0] * e[1])))
    E2 = sp.expand(sp.numer(sp.together(e[4] - e[0] * e[3])))
    print(f"\n================ code {code} ================")
    print(f"  deg(e3-e1e2 numerator) = {sp.Poly(E1,s,v).total_degree()}, "
          f"deg(e5-e1e4 numerator) = {sp.Poly(E2,s,v).total_degree()}")
    R = sp.resultant(sp.Poly(E1, v), sp.Poly(E2, v))
    Rp = sp.Poly(sp.factor(R.as_expr() if hasattr(R, 'as_expr') else R), s)
    print(f"  resultant in s has degree {Rp.degree()}")
    roots = [r for r in Rp.real_roots()]
    cand = [r for r in roots if r.evalf() > 0]
    print(f"  positive real roots of the resultant: "
          f"{[float(r.evalf()) for r in cand]}")
    for r in cand:
        # back-substitute to find v
        p1 = sp.Poly(E1.subs(s, r), v)
        vs = [z for z in p1.real_roots() if z.evalf() > 0]
        for z in vs:
            chk = sp.simplify(E2.subs({s: r, v: z}))
            if sp.simplify(chk) == 0:
                sval = float(r.evalf()); vval = float(z.evalf())
                print(f"  *** EXACT degenerate point: s = {sval:.15f}, "
                      f"v = {vval:.15f}")
                print(f"      beta = {2+sval:.15f}, t = {(1+vval)/sval:.15f}")
                d4 = sp.simplify(hurwitz_minors(e)[2].subs({s: r, v: z}))
                print(f"      D4 there = {sp.simplify(d4)}   "
                      f"(exactly zero: {sp.simplify(d4) == 0})")
                d2v = sp.simplify(hurwitz_minors(e)[0].subs({s: r, v: z}))
                print(f"      D2 there = {sp.simplify(d2v)}")
