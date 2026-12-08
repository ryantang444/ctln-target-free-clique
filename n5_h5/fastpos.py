"""
Lean exact certifier for  f > 0 on the open quadrant  (integer bivariate
polynomials as dicts {(i,j): coeff}, so no sympy expansion blowup).

Primitives, all exact and finitely checkable:
  P1  all coefficients >= 0 and f(0,0) > 0            -> f > 0 on x,y>=0
  P2  incremental Polya: (1+x+y)^k f has all coeffs >= 0 for some k <= KMAX
  P3  sector split: quadrant = {y<=x} U {y>=x};
        y<=x : f(x, x/(1+q)) * (1+q)^degy
        y>=x : f(y/(1+q), y) * (1+q)^degx
      recurse on each (each is again a quadrant problem)
"""
from collections import defaultdict

def pmul(A, B):
    C = defaultdict(int)
    for (i, j), a in A.items():
        if a:
            for (k, l), b in B.items():
                C[(i + k, j + l)] += a * b
    return {m: c for m, c in C.items() if c}

def padd(A, B):
    C = defaultdict(int, A)
    for m, b in B.items():
        C[m] += b
    return {m: c for m, c in C.items() if c}

def pscale(A, s):
    return {m: c * s for m, c in A.items() if c * s}

ONE_XY = {(0, 0): 1, (1, 0): 1, (0, 1): 1}

def nonneg(A):
    return bool(A) and all(c >= 0 for c in A.values())

def deg(A, k):
    return max(m[k] for m in A) if A else 0

def subst_ratio(A, swap):
    """swap=False: y -> x/(1+q), times (1+q)^degy   [sector y<=x]
       swap=True : x -> y/(1+q), times (1+q)^degx   [sector y>=x]
       result is a polynomial in (main, q)."""
    d = deg(A, 1 if not swap else 0)
    out = defaultdict(int)
    for (i, j), c in A.items():
        # y<=x : x^i y^j -> x^(i+j) * (1+q)^(d-j)
        # y>=x : x^i y^j -> y^(i+j) * (1+q)^(d-i)
        e = d - (j if not swap else i)
        # expand (1+q)^e
        binom = 1
        for k in range(e + 1):
            out[(i + j, k)] += c * binom
            binom = binom * (e - k) // (k + 1)
    return {m: c for m, c in out.items() if c}

def certify(A, KMAX=30, MAXDEPTH=7, depth=0, path='.'):
    """returns a certificate string, or None"""
    if not A:
        return None
    if nonneg(A) and A.get((0, 0), 0) > 0:
        return f"{path}: all coefficients >= 0, constant term {A[(0,0)]} > 0"
    if nonneg(A):
        return f"{path}: all coefficients >= 0"
    cur = dict(A)
    for k in range(1, KMAX + 1):
        cur = pmul(cur, ONE_XY)
        if nonneg(cur):
            return f"{path}: Polya k={k} (all coefficients of (1+x+y)^{k}*f are >= 0)"
    if depth >= MAXDEPTH:
        return None
    lo = certify(subst_ratio(A, False), KMAX, MAXDEPTH, depth + 1, path + 'L')
    if lo is None:
        return None
    hi = certify(subst_ratio(A, True), KMAX, MAXDEPTH, depth + 1, path + 'H')
    if hi is None:
        return None
    return lo + "\n" + hi

def to_dict(expr, s, v):
    import sympy as sp
    P = sp.Poly(sp.expand(expr), s, v)
    return {m: int(c) for m, c in zip(P.monoms(), P.coeffs()) if c != 0}

def charts(A):
    """four infinity-charts; each returned poly must be >0 on its quadrant"""
    ds, dv = deg(A, 0), deg(A, 1)
    def shift_recip(A, which):
        # which in {'ss','sr','rs','rr'}: s or 1/(1+.) per variable
        out = defaultdict(int)
        for (i, j), c in A.items():
            # variable 0
            if which[0] == 's':   # s = 1+a : (1+a)^i
                f0 = [(k, 1) for k in range(i + 1)]
                b = 1; f0 = []
                for k in range(i + 1):
                    f0.append((k, b)); b = b * (i - k) // (k + 1)
                p0 = [(k, cc) for k, cc in f0]
                e0 = 0
            else:                 # s = 1/(1+a), multiply by (1+a)^ds
                p0 = []
                e = ds - i; b = 1
                for k in range(e + 1):
                    p0.append((k, b)); b = b * (e - k) // (k + 1)
                e0 = 0
            if which[1] == 's':
                p1 = []; b = 1
                for k in range(j + 1):
                    p1.append((k, b)); b = b * (j - k) // (k + 1)
            else:
                p1 = []; e = dv - j; b = 1
                for k in range(e + 1):
                    p1.append((k, b)); b = b * (e - k) // (k + 1)
            for k0, c0 in p0:
                for k1, c1 in p1:
                    out[(k0, k1)] += c * c0 * c1
        return {m: cc for m, cc in out.items() if cc}
    return {'A s>=1,v>=1': shift_recip(A, 'ss'),
            'B s>=1,v<=1': shift_recip(A, 'sr'),
            'C s<=1,v>=1': shift_recip(A, 'rs'),
            'D s<=1,v<=1': shift_recip(A, 'rr')}
