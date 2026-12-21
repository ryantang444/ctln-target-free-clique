"""
Finishing 74883 and 76900 (and re-deriving 70118 independently).

For f = -D4num write f = sum_j a_j(s) v^j.  The coefficient-wise primitive
showed a_0, a_1 (and sometimes a_4) are positive for ALL s>0, and the only
obstruction is that a_2, a_3 dip negative inside a THIN s-interval:
   74883: a_2 < 0 on (1.2979,1.4221), a_3 < 0 on (1.3195,1.3737)
   76900: a_2 < 0 on (0.8573,0.9348), a_3 < 0 on (0.8373,0.9263)
So choose exact rationals p < q bracketing every positive root of every
a_j, and split s > 0 into three pieces:

  (i)   0 < s <= p      substitute s = p/(1+a),  times (1+a)^{deg_s}
  (ii)  p <= s <= q     substitute s = (p + q*a)/(1+a), times (1+a)^{deg_s}
  (iii) s >= q          substitute s = q + a

Each piece becomes a positivity problem for a polynomial in (a, v) on the
open quadrant, and crucially the s-direction is now COMPACT in pieces (i)
and (ii), which is exactly what blocked Polya before.  On each piece we try
(1) all coefficients >= 0, (2) coefficient-wise in v with each coefficient
a one-variable positive polynomial, (3) Polya.  Everything exact.
"""
import numpy as np, sympy as sp
from certs import Kmat, ek_list, hurwitz_minors
from fastpos import to_dict, certify as polya_certify

s, v, a = sp.symbols('s v a', positive=True)
A = sp.Symbol('A', real=True)

def pos_axis(p):
    """exact: p(A) > 0 for all A > 0 ?"""
    P = sp.Poly(sp.expand(p), A)
    if P.is_zero:
        return False
    rs = [r for r in P.real_roots() if sp.sign(r) > 0]
    if rs:
        return False
    return P.eval(sp.Integer(1)) > 0

def coeffwise(g):
    """g(a,v) > 0 on a,v>0 because every v-coefficient is positive on a>0"""
    P = sp.Poly(sp.expand(g), v)
    any_pos = False
    for j in range(P.degree() + 1):
        c = sp.expand(P.coeff_monomial(v**j) if j > 0 else P.coeff_monomial(1))
        if c == 0:
            continue
        if not pos_axis(c.subs(a, A)):
            return False
        any_pos = True
    return any_pos

def try_all(g, tag):
    g = sp.expand(sp.simplify(g))
    P = sp.Poly(g, a, v)
    if (not P.is_zero) and all(c >= 0 for c in P.coeffs()):
        return f"{tag}: all coefficients >= 0"
    if coeffwise(g):
        return f"{tag}: every v-coefficient is a polynomial positive on a>0 (Sturm)"
    r = polya_certify(to_dict(g, a, v), KMAX=120, MAXDEPTH=2)
    if r:
        return f"{tag}: {r}"
    fa = sp.factor(g)
    return None if fa == g else (f"{tag}: factors as {fa}" if False else None)

for code in (74883, 76900, 70118):
    K = Kmat(code); e = ek_list(K)
    num, _ = sp.fraction(sp.cancel(sp.together(hurwitz_minors(e)[2])))
    f = sp.expand(-num)
    ds = sp.Poly(f, s).degree()
    # bracket every positive root of every v-coefficient
    Pv = sp.Poly(f, v)
    roots = []
    for j in range(Pv.degree() + 1):
        c = sp.expand(Pv.coeff_monomial(v**j) if j > 0 else Pv.coeff_monomial(1))
        if c == 0:
            continue
        roots += [r for r in sp.Poly(c.subs(s, A), A).real_roots() if sp.sign(r) > 0]
    print(f"\n================ code {code} ================")
    if not roots:
        print("  no positive roots at all: coefficient-wise primitive already closes it")
        continue
    lo = min(float(r.evalf()) for r in roots); hi = max(float(r.evalf()) for r in roots)
    p = sp.Rational(int(lo * 10) , 10) if lo > 0.15 else sp.Rational(1, 100)
    q = sp.Rational(int(hi * 10) + 1, 10)
    print(f"  positive roots lie in [{lo:.4f}, {hi:.4f}];  using p={p}, q={q}")
    pieces = {
        f"(i)  0<s<={p}": sp.simplify(f.subs(s, p / (1 + a)) * (1 + a)**ds),
        f"(ii) {p}<=s<={q}": sp.simplify(f.subs(s, (p + q * a) / (1 + a)) * (1 + a)**ds),
        f"(iii) s>={q}": sp.expand(f.subs(s, q + a)),
    }
    allok = True
    for tag, g in pieces.items():
        r = try_all(g, tag)
        print("  " + (r if r else f"{tag}: *** FAILED ***"))
        if not r:
            allok = False
    print("  ==> " + ("CERTIFIED: D4 < 0 on the entire legal region"
                      if allok else "still open"))
