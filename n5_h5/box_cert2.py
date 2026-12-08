"""
Same rigorous box subdivision, but with the strip TRANSLATED to the origin
first.  On s in [1.2,1.5] the monomial s^14 ranges over [12.8, 291], so the
monomial-wise interval bound is hopelessly lossy and subdivision stalls.
Substituting s = p + sigma with sigma in [0, q-p] (a range of 0.3) makes the
bound tight, because the high powers of a small variable are tiny.

Pieces:  v in [0,1]  -> box [0,q-p] x [0,1] in (sigma, v)
         v in [1,inf) -> v = 1/w, times w^{deg_v}; box [0,q-p] x [0,1] in (sigma,w)
Lower bound on a box, with all variables >= 0:
   LB = sum_{c>0} c*lo^exp + sum_{c<0} c*hi^exp     (monotone monomials)
Exact rationals; subdivide the longer side until LB>0.
"""
from fractions import Fraction as Fr
from collections import defaultdict

def translate_s(f, p, ds):
    """s -> p + sigma, exact"""
    binom = [[0] * (ds + 1) for _ in range(ds + 1)]
    for i in range(ds + 1):
        binom[i][0] = 1
        for k in range(1, i + 1):
            binom[i][k] = binom[i - 1][k - 1] + binom[i - 1][k]
    out = defaultdict(Fr)
    for (i, j), c in f.items():
        for k in range(i + 1):
            out[(k, j)] += c * binom[i][k] * p**(i - k)
    return {m: c for m, c in out.items() if c}

def flip_v(f, dv):
    out = defaultdict(Fr)
    for (i, j), c in f.items():
        out[(i, dv - j)] += c
    return {m: c for m, c in out.items() if c}

def lb(f, x1, x2, y1, y2):
    t = Fr(0)
    for (i, j), c in f.items():
        t += c * (x1**i * y1**j if c > 0 else x2**i * y2**j)
    return t

def cert(f, x1, x2, y1, y2, depth=0, maxdepth=60, st=None):
    if st is None:
        st = {'n': 0, 'd': 0}
    st['n'] += 1; st['d'] = max(st['d'], depth)
    if lb(f, x1, x2, y1, y2) > 0:
        return True, st
    if depth >= maxdepth or st['n'] > 4_000_000:
        return False, st
    if (x2 - x1) >= (y2 - y1):
        m = (x1 + x2) / 2
        a, _ = cert(f, x1, m, y1, y2, depth + 1, maxdepth, st)
        if not a:
            return False, st
        return cert(f, m, x2, y1, y2, depth + 1, maxdepth, st)
    m = (y1 + y2) / 2
    a, _ = cert(f, x1, x2, y1, m, depth + 1, maxdepth, st)
    if not a:
        return False, st
    return cert(f, x1, x2, m, y2, depth + 1, maxdepth, st)
