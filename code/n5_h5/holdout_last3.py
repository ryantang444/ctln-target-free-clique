"""
Targeted analysis of the 3 classes whose D4<0 certificate still has a gap:
   70118 (chart A: s>=1,v>=1),  74883 (charts A,B: s>=1),  76900 (chart C: s<=1,v>=1).
Questions: (1) is f = -D4num bounded away from 0 on the failing chart, or does
it approach 0 (so Polya genuinely cannot converge)?  (2) what is the minimising
direction, so the chart can be split along it?
"""
import numpy as np, sympy as sp, mpmath as mp
from certs import Kmat, ek_list, hurwitz_minors
mp.mp.dps = 50
s, v = sp.symbols('s v', positive=True)

TARGET = {70118: [('A', 1, None, 1, None)],
          74883: [('A', 1, None, 1, None), ('B', 1, None, None, 1)],
          76900: [('C', None, 1, 1, None)]}

for code, chs in TARGET.items():
    K = Kmat(code); e = ek_list(K)
    D4 = hurwitz_minors(e)[2]
    num, _ = sp.fraction(sp.cancel(sp.together(D4)))
    f = sp.expand(-num)
    F = sp.Poly(f, s, v)
    print(f"\n================ code {code} ================")
    print(f"  f = -D4num,  deg_s={F.degree(s)} deg_v={F.degree(v)}, "
          f"total={F.total_degree()}")
    print(f"  f factored: {sp.factor(f)}")
    print(f"  f(0,0) = {f.subs({s:0,v:0})}")
    fl = sp.lambdify((s, v), f, 'mpmath')
    for (nm, slo, shi, vlo, vhi) in chs:
        # sample the chart on a log grid (infinite sides go to 1e12)
        S = [mp.mpf(10)**k for k in np.linspace(0, 12, 260)] if slo == 1 else \
            [mp.mpf(10)**k for k in np.linspace(-12, 0, 260)]
        V = [mp.mpf(10)**k for k in np.linspace(0, 12, 280)] if vlo == 1 else \
            [mp.mpf(10)**k for k in np.linspace(-12, 0, 280)]
        best = (mp.inf, None)
        for sv in S:
            for vv in V:
                y = fl(sv, vv)
                if y < best[0]:
                    best = (y, (sv, vv))
        sv, vv = best[1]
        print(f"  chart {nm}: min f over 73k log-grid points = {mp.nstr(best[0],8)} "
              f"at s={mp.nstr(sv,5)}, v={mp.nstr(vv,5)}  (v/s = {mp.nstr(vv/sv,5)})")
        if best[0] <= 0:
            print("     *** f <= 0 HERE: D4 >= 0, so this chart contains a region "
                  "where D4 does not certify instability -- must check the other "
                  "Hurwitz conditions there.")
        else:
            # behaviour along the minimising ray, to see if f -> 0 or +inf
            rho = vv / sv
            print("     f along v = (v/s)*s as s grows: ", end="")
            print(", ".join(mp.nstr(fl(mp.mpf(10)**k, rho * mp.mpf(10)**k), 5)
                            for k in (2, 4, 6, 8, 10)))
