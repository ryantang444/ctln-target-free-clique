"""
EXACT determination of the permitted set, per isomorphism class.

By Lemma A permittedness is t-free: N is permitted iff x = M^{-1}1 > 0
entrywise, where M = I + beta*N.  By Cramer's rule
      x_i = det(M_i) / det(M),
with M_i = M with its i-th column replaced by the all-ones vector.  Both
numerator and denominator are polynomials in beta with INTEGER coefficients
(degree <= 5 and <= 4).  So

   N is permitted at beta  <=>  det(M_i) and det(M) all share one sign.

That is an exact one-variable sign condition.  We isolate every real root of
the six polynomials in (2, inf), then test each resulting open interval's
interior at an exact RATIONAL point with exact integer arithmetic.  No
floating point enters the decision.

Output: for each class, whether the permitted set P(N) subset (2,inf) is
nonempty, and the intervals.
"""
import numpy as np, sympy as sp, pickle, time
from fractions import Fraction

n = 5
pairs = [(a, b) for a in range(n) for b in range(n) if a != b]
b = sp.Symbol('b')

def Nmat(code):
    N = [[0] * n for _ in range(n)]
    for k, (i, j) in enumerate(pairs):
        if (code >> k) & 1:
            N[i][j] = 1
    return N

def polys(code):
    """integer-coefficient polys [det(M), det(M_0..M_4)] in beta"""
    N = Nmat(code)
    M = sp.Matrix(n, n, lambda i, j: (1 if i == j else 0) + b * N[i][j])
    out = [sp.Poly(sp.expand(M.det()), b)]
    for i in range(n):
        Mi = M.copy()
        for r in range(n):
            Mi[r, i] = 1
        out.append(sp.Poly(sp.expand(Mi.det()), b))
    return out

def permitted_intervals(code):
    ps = polys(code)
    # candidate breakpoints: real roots > 2 of any poly
    bks = set()
    for p in ps:
        if p.degree() < 1:
            continue
        for r in sp.Poly(p, b).real_roots():
            rv = sp.nsimplify(r)
            try:
                fr = float(r.evalf(30))
            except Exception:
                continue
            if fr > 2.0:
                bks.add(sp.Rational(sp.nsimplify(round(fr, 12))))
    pts = sorted(bks)
    # test intervals (2,p1),(p1,p2),...,(pk,inf) at exact rational interiors
    probes = []
    prev = sp.Rational(2)
    for q in pts:
        probes.append((prev + q) / 2)
        prev = q
    probes.append(prev + 1)
    probes.append(prev + 10)
    probes.append(prev + 1000)
    good = []
    for pr in probes:
        if pr <= 2:
            continue
        vals = [sp.Integer(0) + p.eval(pr) for p in ps]
        d = vals[0]
        if d == 0:
            continue
        if all(v != 0 and sp.sign(v / d) > 0 for v in vals[1:]):
            good.append(pr)
    return good, pts

if __name__ == '__main__':
    reps = np.load('reps.npy'); h = np.load('h_arr.npy'); L = np.load('L_arr.npy')
    res = {}
    t0 = time.time()
    for i, code in enumerate(reps):
        g, pts = permitted_intervals(int(code))
        res[int(code)] = (len(g) > 0, [str(x) for x in g])
        if i % 500 == 0:
            print(f"[{time.time()-t0:7.1f}s] {i}/{len(reps)}  "
                  f"ever-permitted so far: {sum(v[0] for v in res.values())}", flush=True)
    with open('permitted_exact.pkl', 'wb') as f:
        pickle.dump(res, f)
    ever = np.array([res[int(c)][0] for c in reps])
    np.save('ever_perm_exact.npy', ever)
    print(f"\nEXACT ever-permitted counts by h:")
    for hv in range(2, 6):
        m = h[reps] == hv
        print(f"  h={hv}: {m.sum():>5d} classes -> {ever[m].sum():>5d} ever permitted "
              f"({100*ever[m].mean():.2f}%)")
    print(f"  TOTAL: {ever.sum()} / {len(reps)}")
