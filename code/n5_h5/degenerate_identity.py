r"""THE HIDDEN IDENTITY BEHIND THE TWO DEGENERATE CLASSES (74883, 76900)
======================================================================

RESULTS.md sec.6 established D4 <= 0 for these two classes by exact resultants
plus heavy probing, and sec.6b closed them with a CAD-style decision procedure.
Several things in sec.6 were reported as observations with no derivation:

  (i)   at the degenerate point the characteristic polynomial factors as
        (real root) x (EVEN quartic);
  (ii)  all of D2, D3, D4 vanish there SIMULTANEOUSLY;
  (iii) eliminating v from {numer D4 = 0, d/dv numer D4 = 0} and from
        {numer D4 = 0, d/ds numer D4 = 0} gives two resultants whose gcd
        contains a degree-12 factor APPEARING SQUARED -- called "the exact
        algebraic signature of a double (touching) zero";
  (iv)  cad_exact.py's critical slices happen to include the degenerate s.

All four are consequences of one identity.

-----------------------------------------------------------------------------
THE IDENTITY

K is stable iff  p(w) = w^5 + e1 w^4 + e2 w^3 + e3 w^2 + e4 w + e5  is Hurwitz.
Split p into even and odd parts in w:

    p(w) = h(w^2) + w g(w^2),     h(z) = e1 z^2 + e3 z + e5
                                  g(z) =    z^2 + e2 z + e4

Both are QUADRATICS in z = w^2.  Writing

    A := e3 e4 - e2 e5,     B := e1 e4 - e5,     D2 = e1 e2 - e3,

one has, exactly (verified symbolically below):

    D3 = e3 * D2 - e1 * B
    D4 = D2 * A - B^2  =  -Res_z(h, g)

-----------------------------------------------------------------------------
WHAT IT EXPLAINS

(i)+(ii)  h and g are PROPORTIONAL (h = e1 g) precisely when e3 = e1 e2 and
   e5 = e1 e4, i.e. when  D2 = 0 AND B = 0.  There

       p(w) = e1 g(w^2) + w g(w^2) = (w + e1)(w^4 + e2 w^2 + e4),

   a real root times an even quartic -- observation (i), now forced rather
   than noticed.  And then D2 = 0, D3 = e3 D2 - e1 B = 0, D4 = D2 A - B^2 = 0
   all at once -- observation (ii).  An even quartic has its roots in +/-
   pairs, so two of them have negative real part: the degenerate point is NOT
   a stable point, in one line, with no probing of rings or grids.

(iii)+(iv)  {D2 = 0} and {B = 0} are two curves in the two unknowns (s,v), so
   they meet in ISOLATED points -- which is why the zero of D4 is a point and
   not a curve.  The s-coordinates of those points are the positive roots of

       Res_v( numer D2, numer B ),

   and THIS IS EXACTLY sec.6's degree-12 polynomial -- checked coefficient by
   coefficient below for both classes.  So the square in sec.6's gcd is not a
   mysterious signature: D4 = D2 A - B^2 vanishes on {D2=B=0} and the critical
   -point elimination picks that variety up twice.  The same roots are
   cad_exact.py's critical slices -- observation (iv).

   The practical gain: sec.6 eliminated v from numer(D4), a large dense
   two-variable polynomial.  The same information is the resultant of D2 (12
   terms, degree 5) and B (18 terms) -- far smaller objects.

-----------------------------------------------------------------------------
AND A CLASSIFICATION

A class is degenerate exactly when {D2=0} and {B=0} meet INSIDE the open
quadrant s,v>0.  Run over all 13 stragglers this picks out 74883 and 76900 and
nothing else -- so the identity predicts which classes will resist
certification, rather than discovering it after the fact.

-----------------------------------------------------------------------------
A NECESSARY CONDITION THAT FALLS OUT

Since B^2 >= 0, D4 = D2 A - B^2 > 0 forces D2 and A to have the SAME sign.
Hurwitz already needs D2 > 0, so

    STABILITY REQUIRES  D2 > 0  AND  A > 0,  i.e.  e1 e2 > e3  and  e3 e4 > e2 e5.

Two sign conditions on products of the e_k, no Hurwitz determinant of order
above 2.  Anywhere on the legal region with A <= 0, the graph is unstable
whatever D4 does.  Sec.5 below tests whether {D2>0} n {A>0} is empty for any
of the 13 stragglers -- that would close those in one line.

WHAT IT DOES *NOT* DO.  For 74883 and 76900 both D2 > 0 and A > 0 do occur on
the legal region (sec.5), so the necessary condition is not violated outright
and this does not by itself prove D4 <= 0 everywhere.  The full-quadrant claim
still rests on cad_exact.py.  The identity explains the degeneracy, kills the
degenerate point outright, and shrinks the elimination -- it is not a
replacement for the decision procedure.

Run:  PYTHONPATH=. python3 degenerate_identity.py
"""
import os
import sys

import numpy as np
import sympy as sp
import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from closed_forms import (all_e, hurwitz, stats, code_to_N, sv_numer,
                          bb, tt, ss, vv, zz)

mp.mp.dps = 60
E1, E2, E3, E4, E5 = sp.symbols('e1 e2 e3 e4 e5')

# sec.6's degree-12 factors, transcribed from RESULTS.md
SEC6 = {
    74883: [9, 168, 942, 1078, -3704, -9952, 2912, 25376, 8000, -34560,
            -13568, 18432, 9216],
    76900: [27, 462, 2895, 8456, 12512, 5152, -6608, -1920, 13824, 2048,
            -18688, -6144, 4096],
}
SEC6_S = {74883: '1.3541859816130821', 76900: '0.8796152231086649'}
STRAG = [819, 4915, 4917, 4919, 13107, 13109, 13110, 13111,
         70118, 74883, 76900, 76966, 79298]


def quantities(code):
    d = stats(code_to_N(code))
    E = all_e()
    e = {k: E[k].subs(d) for k in (1, 2, 3, 4, 5)}
    return e, {
        'D2': sp.expand(e[1] * e[2] - e[3]),
        'B': sp.expand(e[1] * e[4] - e[5]),
        'A': sp.expand(e[3] * e[4] - e[2] * e[5]),
    }


if __name__ == '__main__':
    print("=" * 74)
    print("SEC 1  the identity, symbolically in e1..e5")
    H = sp.Matrix([[E1, E3, E5, 0], [1, E2, E4, 0],
                   [0, E1, E3, E5], [0, 1, E2, E4]])
    D2s = sp.expand(H[:2, :2].det())
    D3s = sp.expand(H[:3, :3].det())
    D4s = sp.expand(H.det())
    A, B = sp.expand(E3 * E4 - E2 * E5), sp.expand(E1 * E4 - E5)
    print(f"   D3 - (e3*D2 - e1*B)      = {sp.expand(D3s - (E3*D2s - E1*B))}")
    print(f"   D4 - (D2*A - B^2)        = {sp.expand(D4s - (D2s*A - B**2))}")
    assert sp.expand(D3s - (E3 * D2s - E1 * B)) == 0
    assert sp.expand(D4s - (D2s * A - B**2)) == 0
    h = E1 * zz**2 + E3 * zz + E5
    g = zz**2 + E2 * zz + E4
    res = sp.expand(sp.resultant(h, g, zz))
    print(f"   D4 + Res_z(h,g)          = {sp.expand(D4s + res)}")
    assert sp.expand(D4s + res) == 0
    print("   ==> D3 = e3 D2 - e1 B,  D4 = D2 A - B^2 = -Res_z(h,g).  Exact.")
    print("   h = e1 g  <=>  D2 = 0 and B = 0  <=>  p = (w+e1)(w^4+e2w^2+e4)")

    print("\n" + "=" * 74)
    print("SEC 2  Res_v(numer D2, numer B) == sec.6's degree-12 factor")
    for code in (74883, 76900):
        e, Q = quantities(code)
        nD2, _ = sv_numer(Q['D2'])
        nB, _ = sv_numer(Q['B'])
        R = sp.expand(sp.resultant(nD2, nB, vv))
        co = sp.Poly(R, ss).all_coeffs()
        while co and co[-1] == 0:
            co.pop()
        gg = sp.gcd([sp.Integer(c) for c in co])
        prim = [sp.Integer(c) // gg for c in co]
        print(f"   code {code}: primitive part degree {len(prim)-1}")
        print(f"     computed {prim}")
        print(f"     sec.6    {SEC6[code]}")
        print(f"     MATCH: {prim == SEC6[code]}")
        assert prim == SEC6[code]

    print("\n" + "=" * 74)
    print("SEC 3  at the common zero: the factorisation and the eigenvalues")
    for code in (74883, 76900):
        e, Q = quantities(code)
        nD2, _ = sv_numer(Q['D2'])
        nB, _ = sv_numer(Q['B'])
        s0 = mp.mpf(SEC6_S[code])
        coeffs = sp.Poly(nD2.subs(ss, sp.nsimplify(SEC6_S[code])), vv).all_coeffs()
        vr = mp.polyroots([mp.mpf(str(c)) for c in coeffs],
                          maxsteps=300, extraprec=300)
        fB = sp.lambdify((ss, vv), nB, 'mpmath')
        fD2 = sp.lambdify((ss, vv), nD2, 'mpmath')
        print(f"\n   --- code {code}:  s0 = {mp.nstr(s0, 18)} ---")
        for r in vr:
            if abs(r.imag) > mp.mpf('1e-30') or r.real <= 0:
                continue
            v0 = r.real
            print(f"     v0 = {mp.nstr(v0, 18)}   "
                  f"numer D2 = {mp.nstr(fD2(s0, v0), 6)}   "
                  f"numer B = {mp.nstr(fB(s0, v0), 6)}")
            b0, t0 = 2 + s0, (1 + v0) / s0
            M = code_to_N(code)
            K = mp.matrix(5, 5)
            for i in range(5):
                for j in range(5):
                    K[i, j] = (1 if i == j else 0) + b0 * int(M[i, j]) + t0
            ev = mp.eig(K, left=False, right=False)
            print("       eigenvalues of K: "
                  + ", ".join(mp.nstr(x, 10) for x in ev))
            print("       -> a real root plus a quartet symmetric about the")
            print("          imaginary axis, so two have negative real part:")
            print("          NOT a stable point.  (One line, no probing.)")

    print("\n" + "=" * 74)
    print("SEC 4  classification: which stragglers are degenerate?")
    print("   degenerate <=> {D2=0} meets {B=0} inside the open quadrant")
    degen = []
    for code in STRAG:
        e, Q = quantities(code)
        nD2, _ = sv_numer(Q['D2'])
        nB, _ = sv_numer(Q['B'])
        R = sp.expand(sp.resultant(nD2, nB, vv))
        if R == 0:
            print(f"   {code:6d}: resultant identically zero")
            continue
        rts = [r for r in sp.Poly(R, ss).real_roots() if r > 0]
        hits = []
        for r in rts:
            rN = sp.N(r, 40)
            try:
                for x in sp.Poly(nD2.subs(ss, rN), vv).nroots(n=30):
                    if abs(sp.im(x)) < 1e-18 and sp.re(x) > 0:
                        bv = abs(sp.N(nB.subs({ss: rN, vv: sp.re(x)}), 20))
                        sc = max(abs(sp.N(nB.subs({ss: rN,
                                                   vv: sp.re(x) + 1}), 20)), 1)
                        if bv / sc < 1e-12:
                            hits.append((float(rN), float(sp.re(x))))
            except Exception:
                pass
        if hits:
            degen.append(code)
        print(f"   {code:6d}: {len(rts)} positive s-roots; common zero in the "
              f"open quadrant: "
              + (", ".join(f"(s={a:.10f}, v={b:.10f})" for a, b in hits)
                 if hits else "NONE"))
    print(f"\n   degenerate classes predicted: {degen}")
    assert degen == [74883, 76900], degen
    print("   == exactly the two sec.6 found the hard way.")

    print("\n" + "=" * 74)
    print("SEC 5  the necessary condition  D2 > 0 AND A > 0  (from B^2 >= 0)")
    print("   Step 1: is A sign-definite?  If numer(A) has all nonpositive")
    print("   coefficients then A < 0 on the whole open quadrant, and the class")
    print("   closes in ONE LINE: D2 <= 0 is fatal, and D2 > 0 with A < 0 gives")
    print("   D4 = D2 A - B^2 < 0, also fatal.")
    Adef = []
    for code in STRAG:
        e, Q = quantities(code)
        nA, _ = sv_numer(Q['A'])
        cs = sp.Poly(nA, ss, vv).coeffs()
        npos = sum(1 for c in cs if c > 0)
        if npos == 0:
            Adef.append(code)
        print(f"   {code:6d}: numer(A) {len(cs):2d} terms, {npos:2d} positive"
              + ("   *** A < 0 EVERYWHERE -> ONE-LINE CLOSURE ***"
                 if npos == 0 else ""))
    print(f"\n   classes closed outright by A < 0: {Adef}")
    assert Adef == [76966], Adef
    print("   (76966's stage-F certificate was a Sturm argument on D4; this")
    print("    replaces it with a single coefficient-sign check on A.)")

    print("\n   Step 2: for the rest, is {D2>0} n {A>0} empty?  Sampled with")
    print("   EXACT RATIONALS, one per cell of the critical-slice decomposition")
    print("   of both curves -- NOT on a decade grid.  A decade grid reports")
    print("   'empty' for 74883 and 76900, and is wrong: the region where both")
    print("   are positive is thin.  (Same shape as the project's trap 2 -- a")
    print("   coverage gap disguised as a filter.)")
    for code in (74883, 76900, 79298):
        e, Q = quantities(code)
        nD2, _ = sv_numer(Q['D2'])
        nA, _ = sv_numer(Q['A'])
        crit = []
        for poly in (nD2, nA):
            pv = sp.Poly(poly, vv)
            for q in (pv.LC(), sp.discriminant(poly, vv), poly.subs(vv, 0)):
                q = sp.expand(q)
                if q == 0 or q.is_number:
                    continue
                crit += [r for r in sp.Poly(q, ss).real_roots() if r > 0]
        crit = sorted(set(crit))
        spts, prevN = [], sp.Float(0, 40)
        for c in list(crit) + [None]:
            if c is None:
                spts.append(prevN + 1)
            else:
                cN = sp.Float(sp.N(c, 40), 40)
                spts.append((prevN + cN) / 2)
                prevN = cN
        spts = [sp.Rational(float(p)).limit_denominator(10**7)
                for p in spts if float(p) > 0]
        found = []
        for s_ in spts:
            rts = set()
            for poly in (nD2, nA):
                try:
                    rts |= {r for r in sp.Poly(sp.expand(poly.subs(ss, s_)),
                                               vv).real_roots() if r > 0}
                except Exception:
                    pass
            vpts, prevv = [], sp.Float(0, 40)
            for r in sorted(rts) + [None]:
                if r is None:
                    vpts.append(sp.Rational(float(prevv) + 1)
                                .limit_denominator(10**7))
                else:
                    rN = sp.Float(sp.N(r, 40), 40)
                    vpts.append(sp.Rational(float((prevv + rN) / 2))
                                .limit_denominator(10**7))
                    prevv = rN
            for v_ in vpts:
                if v_ <= 0:
                    continue
                a = sp.Rational(sp.expand(nA.subs({ss: s_, vv: v_})))
                b = sp.Rational(sp.expand(nD2.subs({ss: s_, vv: v_})))
                if a > 0 and b > 0:
                    found.append((s_, v_))
        print(f"     {code:6d}: {len(spts)} s-slices; exact points with BOTH "
              f"A>0 and D2>0: {len(found)}")
        if found:
            s_, v_ = found[0]
            d4 = sp.Rational(sp.expand(
                (sp.expand(Q['D2']) * sp.expand(Q['A'])
                 - sp.expand(Q['B'])**2).subs({bb: 2 + s_,
                                               tt: (1 + v_) / s_})))
            print(f"              witness s={s_}, v={v_}")
            print(f"              there D4 = {sp.nsimplify(d4)} "
                  f"({'<= 0, consistent' if d4 <= 0 else 'POSITIVE -- ALARM'})")
            assert d4 <= 0
    print("\n   So for 74883 and 76900 the necessary condition is NOT violated:")
    print("   both D2>0 and A>0 occur, and there B^2 still dominates D2*A.")
    print("   That is a genuinely two-dimensional inequality, which is why the")
    print("   full-quadrant claim still rests on cad_exact.py.  The identity")
    print("   explains and localises the degeneracy and closes 76966 outright;")
    print("   it does not replace the decision procedure for these two.")

    print("\nALL CHECKS PASSED")
