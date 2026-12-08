"""
A general, rigorous certifier for "f > 0 on the open quadrant s,v > 0",
built from three exact, hand-checkable primitives:

 (1) FACTOR.  Factor f over Q.  If every factor is either an even power or a
     polynomial with all coefficients >= 0 (and at least one factor is
     strictly positive on the quadrant, e.g. a positive constant term with
     nonnegative coefficients), then f > 0.  [This closes code 70118:
       -D4num = 2*(4s^3-s^2 v+15s^2+12sv+20s+8v+8)^2
                 *(4s^4+11s^3v+27s^3+60s^2v+68s^2+40sv^2+116sv+76s+30v^2+60v+30)
     -- a perfect square times an all-positive-coefficient polynomial.]

 (2) POLYA.  If all coefficients of (1+x+y)^k f are >= 0 for some k, then
     f >= 0 on x,y >= 0.

 (3) SECTOR SPLIT.  The quadrant is the union of {y<=x} and {y>=x}.  On
     {y<=x} substitute y -> x/(1+q) (q>=0) and multiply by (1+q)^deg_y; on
     {y>=x} substitute x -> y/(1+q).  Each piece is again a positivity
     problem on a quadrant, and the bad direction that blocked Polya has been
     pushed onto an axis.  Recurse.

Primitives (2) and (3) are applied after the four infinity-charts
   A: x=1+a,y=1+b   B: x=1+a,y=1/(1+b)   C: x=1/(1+a),y=1+b   D: both reciprocal
whose union is exactly the open quadrant.  Everything is exact rational
arithmetic; the output is a finite certificate tree.
"""
import sympy as sp

KMAX = 45
MAXDEPTH = 4

def all_nonneg(expr, xs):
    P = sp.Poly(sp.expand(expr), *xs)
    return (not P.is_zero) and all(c >= 0 for c in P.coeffs())

def factor_cert(f, xs):
    """(1) factorisation certificate"""
    fa = sp.factor(f)
    facs = fa.as_ordered_factors() if fa.is_Mul else [fa]
    detail = []
    strict = False
    for g in facs:
        base, exp = (g.base, g.exp) if g.is_Pow else (g, sp.Integer(1))
        if base.is_number:
            if base <= 0:
                return None
            strict = True; detail.append(f"constant {base}**{exp} > 0")
            continue
        if all_nonneg(base, xs):
            P = sp.Poly(sp.expand(base), *xs)
            if P.eval(dict(zip(xs, [0] * len(xs)))) > 0:
                strict = True
            detail.append(f"({base})**{exp}: all coefficients >= 0")
        elif exp.is_Integer and exp % 2 == 0:
            detail.append(f"({base})**{exp}: even power, >= 0")
        else:
            return None
    return detail if strict else None

def polya_cert(f, xs, kmax=KMAX):
    P = sp.Poly(sp.expand(f), *xs)
    if P.is_zero:
        return None
    base = 1 + sum(xs)
    for k in range(kmax + 1):
        if all_nonneg(base**k * P.as_expr(), xs):
            return k
    return None

def certify(f, xs, depth=0, label='root'):
    """returns a certificate tree, or None if it could not be certified"""
    x, y = xs
    c = factor_cert(f, xs)
    if c:
        return {'label': label, 'via': 'factorisation', 'detail': c}
    k = polya_cert(f, xs)
    if k is not None:
        return {'label': label, 'via': f'Polya k={k}'}
    if depth >= MAXDEPTH:
        return None
    # (3) sector split
    q = sp.Symbol(f'q{depth}', positive=True)
    P = sp.Poly(sp.expand(f), x, y)
    dy, dx = P.degree(y), P.degree(x)
    lo = sp.expand(sp.simplify(f.subs(y, x / (1 + q)) * (1 + q)**dy))   # y<=x
    hi = sp.expand(sp.simplify(f.subs(x, y / (1 + q)) * (1 + q)**dx))   # y>=x
    a = certify(lo, (x, q), depth + 1, label + f'/[{y}<={x}]')
    if a is None:
        return None
    b = certify(hi, (y, q), depth + 1, label + f'/[{y}>={x}]')
    if b is None:
        return None
    return {'label': label, 'via': 'sector split', 'children': [a, b]}

def certify_quadrant(f, s, v):
    """full certificate that f>0 on s,v>0, via the four infinity-charts"""
    a, b = sp.symbols('a b', positive=True)
    P = sp.Poly(sp.expand(f), s, v)
    ds, dv = P.degree(s), P.degree(v)
    chart_defs = {
        'A s>=1,v>=1': (f.subs({s: 1 + a, v: 1 + b}), 1),
        'B s>=1,v<=1': (f.subs({s: 1 + a, v: 1 / (1 + b)}) * (1 + b)**dv, 1),
        'C s<=1,v>=1': (f.subs({s: 1 / (1 + a), v: 1 + b}) * (1 + a)**ds, 1),
        'D s<=1,v<=1': (f.subs({s: 1 / (1 + a), v: 1 / (1 + b)})
                        * (1 + a)**ds * (1 + b)**dv, 1),
    }
    # the whole-quadrant shortcut first
    whole = factor_cert(f, (s, v)) or polya_cert(f, (s, v))
    if whole:
        return {'whole_quadrant': whole}
    out = {}
    for nm, (g, _) in chart_defs.items():
        out[nm] = certify(sp.expand(sp.simplify(g)), (a, b), 0, nm)
    return out
