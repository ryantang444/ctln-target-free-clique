"""
Fast exact strip bisection, pure integer arithmetic.

f(s,v) = sum c_{ij} s^i v^j with integer c.  For a rational sub-interval
[l, r] = [P/D, Q/D] substitute the bijection  s = (P + Q*a)/(D*(1+a)),
a >= 0  (a=0 -> s=l, a->inf -> s=r), and multiply by the positive quantity
D^{ds} (1+a)^{ds}:

    F(a,v) = sum_{ij} c_{ij} * D^{ds-i} * (P + Q a)^i * (1+a)^{ds-i} * v^j

which is an integer polynomial in (a,v).  f > 0 on [l,r) x (0,inf)  <==
F has all coefficients >= 0 and a positive constant term.  If that test
fails, bisect [l,r] and recurse.  All integers, no sympy, no root isolation.
"""
from collections import defaultdict
from fractions import Fraction as Fr

def ppow(base, e):
    out = {(0, 0): 1}
    for _ in range(e):
        nxt = defaultdict(int)
        for (i, j), c in out.items():
            for (k, l), d in base.items():
                nxt[(i + k, j + l)] += c * d
        out = {m: c for m, c in nxt.items() if c}
    return out

def subst(f, P, Q, D, ds):
    """integer polynomial F(a,v) as above"""
    linA = {(1, 0): Q, (0, 0): P}        # P + Q a
    onep = {(1, 0): 1, (0, 0): 1}        # 1 + a
    powA = [ppow(linA, i) for i in range(ds + 1)]
    powB = [ppow(onep, i) for i in range(ds + 1)]
    out = defaultdict(int)
    for (i, j), c in f.items():
        A = powA[i]; B = powB[ds - i]; sc = c * D**(ds - i)
        for (ia, _), ca in A.items():
            for (ib, _), cb in B.items():
                out[(ia + ib, j)] += sc * ca * cb
    return {m: c for m, c in out.items() if c}

ONE_AV = {(0, 0): 1, (1, 0): 1, (0, 1): 1}

def pmul(A, B):
    C = defaultdict(int)
    for (i, j), x in A.items():
        for (k, l), y in B.items():
            C[(i + k, j + l)] += x * y
    return {m: c for m, c in C.items() if c}

def ok(F, kmax=25):
    if not F:
        return None
    if all(c >= 0 for c in F.values()):
        return "all coefficients >= 0"
    cur = dict(F)
    for k in range(1, kmax + 1):
        cur = pmul(cur, ONE_AV)
        if all(c >= 0 for c in cur.values()):
            return f"Polya k={k}"
    return None

def bisect(f, ds, l, r, depth=0, maxdepth=22, out=None):
    if out is None:
        out = []
    D = l.denominator * r.denominator
    P = l.numerator * r.denominator
    Q = r.numerator * l.denominator
    c = ok(subst(f, P, Q, D, ds))
    if c:
        out.append((l, r, c)); return True
    if depth >= maxdepth:
        out.append((l, r, None)); return False
    m = (l + r) / 2
    a = bisect(f, ds, l, m, depth + 1, maxdepth, out)
    b = bisect(f, ds, m, r, depth + 1, maxdepth, out)
    return a and b

def half_lines(f, ds, p, q):
    """pieces (i) 0<s<=p   and  (iii) s>=q"""
    # (i): s = p/(1+a), times (1+a)^ds  ->  sum c_ij p^i (1+a)^{ds-i} v^j / D^i
    Dp = p.denominator; Np = p.numerator
    onep = {(1, 0): 1, (0, 0): 1}
    powB = [ppow(onep, i) for i in range(ds + 1)]
    oi = defaultdict(int)
    for (i, j), c in f.items():
        sc = c * Np**i * Dp**(ds - i)
        for (ib, _), cb in powB[ds - i].items():
            oi[(ib, j)] += sc * cb
    # (iii): s = q + a
    Dq = q.denominator; Nq = q.numerator
    lin = {(1, 0): Dq, (0, 0): Nq}
    powA = [ppow(lin, i) for i in range(ds + 1)]
    oiii = defaultdict(int)
    for (i, j), c in f.items():
        sc = c * Dq**(ds - i)
        for (ia, _), ca in powA[i].items():
            oiii[(ia, j)] += sc * ca
    return ({m: c for m, c in oi.items() if c},
            {m: c for m, c in oiii.items() if c})
