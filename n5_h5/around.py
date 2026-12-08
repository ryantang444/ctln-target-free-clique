"""
DECISIVE CHECK.  At the degenerate point the characteristic polynomial of K
factors as (w+r)(w^4 + A w^2 + B) -- a real root plus an EVEN quartic -- so
e3 = e1 e2 and e5 = e1 e4, which forces D2 = D3 = D4 = 0 simultaneously.
{D4 = 0} is one equation in two unknowns, so it is generically a CURVE; if it
is a curve through the legal region then D4 is POSITIVE on one side of it and
D4 <= 0 is simply false there.  In that case the other Hurwitz conditions
must be checked on that side -- and if they all hold, it is a counterexample.

So: sample a ring of points around the degenerate point and look at the signs.
"""
import sympy as sp, mpmath as mp
from certs import Kmat, ek_list, hurwitz_minors
mp.mp.dps = 50
s, v = sp.symbols('s v', positive=True)
NAMES = ['e1','e2','e3','e4','e5','D2','D3','D4']
PTS = {74883: ('1.35418598161461', '2.87012914635148'),
       76900: ('0.879615223108319', '4.57237793526262')}

for code, (s0, v0) in PTS.items():
    K = Kmat(code); e = ek_list(K)
    fl = []
    for q in list(e) + list(hurwitz_minors(e)):
        num, _ = sp.fraction(sp.cancel(sp.together(q)))
        fl.append(sp.lambdify((s, v), sp.expand(num), 'mpmath'))
    S0, V0 = mp.mpf(s0), mp.mpf(v0)
    print(f"\n================ code {code} ================")
    print(f"  centre s={S0} v={V0}")
    for rad in ('1e-2', '1e-3', '1e-4'):
        R = mp.mpf(rad)
        print(f"  --- ring radius {rad} ---")
        anypos = False
        feas = 0
        for k in range(16):
            th = 2 * mp.pi * k / 16
            sv = S0 + R * mp.cos(th); vv = V0 + R * mp.sin(th)
            vals = [f(sv, vv) for f in fl]
            d4 = vals[7]
            if d4 > 0:
                anypos = True
                bad = [NAMES[i] for i, x in enumerate(vals) if x <= 0]
                if not bad:
                    feas += 1
                print(f"    theta={float(th):5.2f}: D4num=+{mp.nstr(d4,6):<12s} "
                      f"others failing: {bad if bad else 'NONE -> ALL HURWITZ HOLD'}")
        if not anypos:
            print("    D4num <= 0 at all 16 ring points")
        if feas:
            print(f"    *** {feas} ring points satisfy EVERY Hurwitz condition ***")
