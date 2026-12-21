"""
Validation of cad_exact.py against (a) independent numeric probing and
(b) the stage-D certificates computed by certs.py.

(a) SOUNDNESS.  A wrong 'nonpos' verdict would wrongly close a class, so
    every verdict is re-probed at random (s,v) spanning 12 orders of
    magnitude, in 50-digit mpmath (never doubles -- see RESULTS.md sec.8.3).
    A 'nonpos' verdict that is ever contradicted is a hard failure.

(b) AGREEMENT.  For a sample of the classes that certs.py closed with an
    all-nonpositive-coefficient certificate, cad_exact must independently
    reach 'nonpos' on the SAME quantity.  All-nonpositive coefficients imply
    nonpositivity on the quadrant, so disagreement means one of the two is
    broken.
"""
import pickle, random, sys
import sympy as sp
import mpmath as mp
from certs import Kmat, ek_list, hurwitz_minors
from cad_exact import numerators, prove_nonpositive, QUANTS

mp.mp.dps = 50
s, v = sp.symbols('s v', positive=True)
random.seed(20261207)

HOLDOUT = [70118, 74883, 76900, 76966, 79298]
NPROBE = 400


def probe_points(n):
    pts = []
    for _ in range(n):
        es = random.uniform(-6, 6)
        ev = random.uniform(-6, 6)
        pts.append((mp.mpf(10) ** es, mp.mpf(10) ** ev))
    for a in (-6, -3, 0, 3, 6):
        for b in (-6, -3, 0, 3, 6):
            pts.append((mp.mpf(10) ** a, mp.mpf(10) ** b))
    return pts


def check(code, probe=True):
    rows = []
    pts = probe_points(NPROBE) if probe else []
    for name, num in numerators(code):
        verdict, _ = prove_nonpositive(num)
        viol = None
        if probe:
            fn = sp.lambdify((s, v), sp.expand(num), 'mpmath')
            worst = None
            for (ss, vv) in pts:
                val = fn(ss, vv)
                if worst is None or val > worst[0]:
                    worst = (val, ss, vv)
            if verdict.startswith('nonpos') and worst[0] > 0:
                viol = worst
            rows.append((name, verdict, worst))
        else:
            rows.append((name, verdict, None))
        if viol:
            print(f"  *** SOUNDNESS FAILURE {code} {name}: verdict {verdict} but "
                  f"numer = {mp.nstr(viol[0], 8)} > 0 at s={mp.nstr(viol[1],8)}, "
                  f"v={mp.nstr(viol[2],8)}")
            return rows, False
    return rows, True


ok = True
print("=" * 70)
print("(a) soundness probe on the five holdout classes "
      f"({NPROBE}+25 points each, 50 dps)")
for code in HOLDOUT:
    rows, good = check(code)
    ok &= good
    nm, verdict, worst = next(r for r in rows if r[1].startswith('nonpos'))
    print(f"  {code}: {nm} {verdict:14s} max numer over probe = "
          f"{mp.nstr(worst[0], 6):>14s}  (must be <= 0)")

print("\n(b) agreement with the stage-D certificates in h5_certs.pkl")
with open('h5_certs.pkl', 'rb') as fh:
    certs = pickle.load(fh)
certified = sorted(c for c, val in certs.items() if val[0])
sample = certified[::max(1, len(certified) // 25)][:25]
print(f"  {len(certified)} certified classes; checking {len(sample)}")
agree = disagree = 0
for code in sample:
    want = certs[code][0]
    rows, good = check(code, probe=False)
    got = {nm: vd for nm, vd, _ in rows}
    if got.get(want, '').startswith('nonpos'):
        agree += 1
    else:
        disagree += 1
        ok = False
        print(f"  *** DISAGREEMENT {code}: certs.py says {want} is <=0, "
              f"cad_exact says {got.get(want)}")
print(f"  agree {agree}/{len(sample)}, disagree {disagree}")

print("\n(c) the two degenerate classes: equality really is attained")
for code in (74883, 76900):
    K = Kmat(code)
    num, _ = sp.fraction(sp.cancel(sp.together(hurwitz_minors(ek_list(K))[2])))
    fn = sp.lambdify((s, v), sp.expand(-num), 'mpmath')
    # the (s,v) coordinates of the degenerate points, as located by around.py
    s0, v0 = {74883: ('1.35418598161461', '2.87012914635148'),
              76900: ('0.879615223108319', '4.57237793526262')}[code]
    S0, V0 = mp.mpf(s0), mp.mpf(v0)
    val = fn(S0, V0)
    near = abs(fn(S0 + mp.mpf('0.01'), V0))
    print(f"  {code}: s={mp.nstr(S0,16)} v={mp.nstr(V0,16)}  "
          f"-numer(D4) = {mp.nstr(val, 6)}  "
          f"(a point 0.01 away gives {mp.nstr(near, 6)})")

print("\n" + ("VALIDATION PASSED" if ok else "VALIDATION FAILED"))
sys.exit(0 if ok else 1)
