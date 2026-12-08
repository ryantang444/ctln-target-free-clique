"""
Code 74883 is a NEAR-MISS: -D4num dips to about 16 (against coefficients of
size 1e5-1e6) near s ~ 1.3545, v ~ 2.894.  D4 = 0 is exactly the Hurwitz
stability boundary, so this needs settling to high precision: does D4 stay
negative, or does it cross zero?  If it crosses AND the other Hurwitz
conditions hold there, that is a genuine n=5 counterexample.
"""
import sympy as sp, mpmath as mp, numpy as np
from certs import Kmat, ek_list, hurwitz_minors
mp.mp.dps = 60
s, v = sp.symbols('s v', positive=True)
NAMES = ['e1','e2','e3','e4','e5','D2','D3','D4']

for code in (74883, 76900):
    K = Kmat(code); e = ek_list(K)
    qs = list(e) + list(hurwitz_minors(e))
    fl = []
    for q in qs:
        num, _ = sp.fraction(sp.cancel(sp.together(q)))
        fl.append(sp.lambdify((s, v), sp.expand(num), 'mpmath'))
    nD4 = lambda S, V: -fl[7](S, V)
    print(f"\n================ code {code} ================")
    # coarse then successively refined local search for the minimum of -D4
    lo_s, hi_s = mp.mpf('0.5'), mp.mpf('3')
    lo_v, hi_v = mp.mpf('0.5'), mp.mpf('20')
    for it in range(14):
        S = [lo_s + (hi_s - lo_s) * i / 60 for i in range(61)]
        V = [lo_v + (hi_v - lo_v) * i / 60 for i in range(61)]
        best = (mp.inf, None)
        for sv in S:
            for vv in V:
                y = nD4(sv, vv)
                if y < best[0]:
                    best = (y, (sv, vv))
        bs, bv = best[1]
        ws, wv = (hi_s - lo_s) / 12, (hi_v - lo_v) / 12
        lo_s, hi_s = max(mp.mpf('1e-9'), bs - ws), bs + ws
        lo_v, hi_v = max(mp.mpf('1e-9'), bv - wv), bv + wv
    y, (bs, bv) = best
    beta = 2 + bs; t = (1 + bv) / bs
    print(f"  min of -D4num = {mp.nstr(y, 15)}")
    print(f"    at s = {mp.nstr(bs, 15)},  v = {mp.nstr(bv, 15)}")
    print(f"    i.e. beta = {mp.nstr(beta, 15)},  t = {mp.nstr(t, 15)}")
    print(f"  => D4 {'STAYS NEGATIVE (min of -D4 > 0)' if y > 0 else 'CROSSES ZERO'}"
          f"  [margin {mp.nstr(y,8)}]")
    vals = [f(bs, bv) for f in fl]
    print("  all Hurwitz quantities at that point:")
    for nm, x in zip(NAMES, vals):
        print(f"     {nm:3s} = {mp.nstr(x, 10):>22s}   {'OK(+)' if x > 0 else 'FAILS(-)'}")
    # the true eigenvalues there, in high precision
    N = sp.zeros(5, 5)
    pairs = [(a, b) for a in range(5) for b in range(5) if a != b]
    for k, (a, b) in enumerate(pairs):
        if (code >> k) & 1:
            N[a, b] = 1
    Km = mp.matrix(5, 5)
    for i in range(5):
        for j in range(5):
            Km[i, j] = (1 if i == j else 0) + beta * int(N[i, j]) + t
    ev = mp.eig(Km, left=False, right=False)
    print("  eigenvalues of K there:", [mp.nstr(z, 10) for z in ev])
    print(f"  min real part = {mp.nstr(min(z.real for z in ev), 12)}  "
          f"(>0 would mean STABLE)")
    x = mp.lu_solve(Km, mp.matrix([1]*5))
    print(f"  K^-1 1 = {[mp.nstr(z,8) for z in x]}  -> permitted: {all(z>0 for z in x)}")
