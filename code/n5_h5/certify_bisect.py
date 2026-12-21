"""
Final step: the compact s-strip.

After the three-way split, pieces (i) 0<s<=p and (iii) s>=q close instantly
("all coefficients >= 0" after the corresponding substitution).  What is
left is a COMPACT interval p <= s <= q crossed with v > 0.  On a compact
s-interval the obstruction that defeated Polya (unbounded s with
deg_s >> deg_v) is gone, so plain bisection terminates:

  for a sub-interval [l,r] substitute  s = (l + r*a)/(1+a),  a >= 0
  (a bijection [l,r) <- [0,inf)), multiply by (1+a)^{deg_s}, and test
     (1) all coefficients >= 0
     (2) every v-coefficient a one-variable polynomial positive on a>0
     (3) Polya
  if none fires, bisect [l,r] and recurse.

Termination is guaranteed because f > 0 on the compact set
[p,q] x [0,infinity] (a_0 > 0 at v=0 and a_4 > 0 at v=infinity).
The output is a finite list of exact rational sub-intervals, each with its
own one-line certificate -- a complete, hand-checkable proof.
"""
import numpy as np, sympy as sp
from certs import Kmat, ek_list, hurwitz_minors
from fastpos import to_dict, certify as polya_certify

s, v, a = sp.symbols('s v a', positive=True)
A = sp.Symbol('A', real=True)

def pos_axis(p):
    P = sp.Poly(sp.expand(p), A)
    if P.is_zero:
        return False
    if [r for r in P.real_roots() if sp.sign(r) > 0]:
        return False
    return P.eval(sp.Integer(1)) > 0

def test(g):
    g = sp.expand(g)
    P = sp.Poly(g, a, v)
    if (not P.is_zero) and all(c >= 0 for c in P.coeffs()):
        return "all coefficients >= 0"
    Pv = sp.Poly(g, v); okall = True; anyp = False
    for j in range(Pv.degree() + 1):
        c = sp.expand(Pv.coeff_monomial(v**j) if j > 0 else Pv.coeff_monomial(1))
        if c == 0:
            continue
        if not pos_axis(c.subs(a, A)):
            okall = False; break
        anyp = True
    if okall and anyp:
        return "every v-coefficient positive on a>0 (Sturm)"
    r = polya_certify(to_dict(g, a, v), KMAX=60, MAXDEPTH=1)
    return r if r else None

def do_strip(f, ds, l, r, depth=0, out=None):
    if out is None:
        out = []
    g = sp.simplify(f.subs(s, (l + r * a) / (1 + a)) * (1 + a)**ds)
    c = test(g)
    if c:
        out.append((l, r, c)); return out, True
    if depth > 14:
        out.append((l, r, None)); return out, False
    m = sp.Rational(l + r, 2)
    o1, k1 = do_strip(f, ds, l, m, depth + 1, out)
    o2, k2 = do_strip(f, ds, m, r, depth + 1, out)
    return o2, (k1 and k2)

for code, (p, q) in [(74883, (sp.Rational(6,5), sp.Rational(3,2))),
                     (76900, (sp.Rational(4,5), sp.Integer(1))),
                     (70118, (sp.Rational(63,5), sp.Integer(50)))]:
    K = Kmat(code); e = ek_list(K)
    num, _ = sp.fraction(sp.cancel(sp.together(hurwitz_minors(e)[2])))
    f = sp.expand(-num); ds = sp.Poly(f, s).degree()
    print(f"\n================ code {code} ================", flush=True)
    # (i) and (iii)
    gi = sp.expand(sp.simplify(f.subs(s, p / (1 + a)) * (1 + a)**ds))
    giii = sp.expand(f.subs(s, q + a))
    for tag, g in ((f"(i)  0<s<={p}", gi), (f"(iii) s>={q}", giii)):
        c = test(g)
        print(f"  {tag}: {c if c else '*** FAILED ***'}")
    print(f"  (ii) {p}<=s<={q}: bisecting...", flush=True)
    out, ok = do_strip(f, ds, p, q)
    for (l, r, c) in out:
        print(f"      s in [{l}, {r}]: {c if c else '*** FAILED ***'}")
    print(f"  ==> strip closed with {len(out)} sub-intervals: {ok}")
