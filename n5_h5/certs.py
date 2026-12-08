"""
Machine-found, HUMAN-CHECKABLE instability certificates on the legal region.

Setup.  chi(z) = det(zI - K).  All eigenvalues of K have positive real part
iff p(w) = -chi(-w) = w^5 + e1 w^4 + e2 w^3 + e3 w^2 + e4 w + e5 is Hurwitz,
where e_k = sum of the principal k x k minors of K.  NECESSARY conditions:
      e_k > 0  (k=1..5)   and   the Hurwitz minors  D2, D3, D4 > 0.

Legal region.  beta > 2, t > 0, t(beta-2) > 1.  Substitute
      beta = 2 + s ,      t = (1 + v)/s ,        s > 0, v > 0,
which is a BIJECTION onto the legal region.  Multiply any candidate
quantity Q(beta,t) by s^deg to clear denominators (s^deg > 0, so signs are
unaffected) and expand in (s,v).

CERTIFICATE.  If every coefficient of s^a v^b in that expansion is <= 0
(and some coefficient is < 0), then Q < 0 on the whole legal region -- so
the necessary condition Q > 0 fails everywhere and the graph is unstable at
EVERY legal (beta,t).  This is a finite, exact, hand-checkable witness: no
sampling, no grid, no floating point.
"""
import numpy as np, sympy as sp
from itertools import combinations

n = 5
pairs = [(a, b) for a in range(n) for b in range(n) if a != b]
s, v = sp.symbols('s v', positive=True)
beta_e = 2 + s
t_e = (1 + v) / s

def Kmat(code):
    N = sp.zeros(n, n)
    for k, (a, b) in enumerate(pairs):
        if (code >> k) & 1:
            N[a, b] = 1
    return sp.eye(n) + beta_e * N + t_e * sp.ones(n, n)

def ek_list(K):
    """elementary symmetric functions e1..e5 of the eigenvalues of K
       = sums of principal minors."""
    out = []
    for k in range(1, n + 1):
        tot = 0
        for S in combinations(range(n), k):
            tot += K[list(S), list(S)].det()
        out.append(sp.together(sp.expand(tot)))
    return out

def hurwitz_minors(e):
    """D2,D3,D4 of p(w)=w^5+e1 w^4+e2 w^3+e3 w^2+e4 w+e5 (a1..a5 = e1..e5)."""
    a1, a2, a3, a4, a5 = e
    H = sp.Matrix([[a1, a3, a5, 0, 0],
                   [1,  a2, a4, 0, 0],
                   [0,  a1, a3, a5, 0],
                   [0,  1,  a2, a4, 0],
                   [0,  0,  a1, a3, a5]])
    return [H[:k, :k].det() for k in (2, 3, 4)]

def try_cert(code, with_minors=True):
    """return (name, poly) of the first all-nonpositive-coefficient witness."""
    K = Kmat(code)
    e = ek_list(K)
    cands = [(f'e{i+1}', e[i]) for i in range(n)]
    if with_minors:
        cands += [(f'D{k}', q) for k, q in zip((2, 3, 4), hurwitz_minors(e))]
    for name, q in cands:
        num, den = sp.fraction(sp.cancel(sp.together(q)))
        # den is a positive power of s  =>  sign(q) = sign(num)
        pd = sp.Poly(sp.expand(num), s, v)
        cs = pd.coeffs()
        if all(c <= 0 for c in cs) and any(c < 0 for c in cs):
            return name, sp.factor(num), sp.factor(den)
        if all(c >= 0 for c in cs) and any(c > 0 for c in cs):
            pass  # strictly positive: this condition is satisfied, no info
    return None, None, None

if __name__ == '__main__':
    import sys, pickle, time
    codes = [int(x) for x in np.load(sys.argv[1])]
    out = {}
    t0 = time.time()
    for i, c in enumerate(codes):
        nm, num, den = try_cert(c)
        out[c] = (nm, sp.srepr(num) if num is not None else None)
        if i % 25 == 0:
            got = sum(1 for x in out.values() if x[0])
            print(f"[{time.time()-t0:7.1f}s] {i}/{len(codes)}  certified={got}", flush=True)
    with open(sys.argv[2], 'wb') as f:
        pickle.dump(out, f)
    got = sum(1 for x in out.values() if x[0])
    print(f"\nCERTIFIED {got}/{len(codes)} by a single all-nonpositive-coefficient "
          f"Hurwitz quantity.")
    import collections
    print(collections.Counter(x[0] for x in out.values()))
