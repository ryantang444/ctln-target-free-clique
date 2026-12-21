r"""
EXACT decision of "Q <= 0 on the whole legal region", with no SDP solver and
no sampling -- including the two degenerate classes whose zero touches the
region, which no coefficient-sign / Polya / SOS-with-rational-rounding
certificate can witness (see RESULTS.md sec.6).

The gap this closes.  Stages D and F certify instability by exhibiting a
Hurwitz quantity whose (s,v)-expansion has all coefficients <= 0 (or factors
into a square times an all-positive polynomial).  Both witness STRICT
negativity.  Codes 74883 and 76900 have -numer(D4) >= 0 with an isolated
interior zero, so no such witness exists and RESULTS.md sec.10 listed an
SOS/Positivstellensatz witness (needing an SDP solver) as the open item.

The procedure used here instead.  Write f = -numer(Q) in ZZ[s,v] and decide
f >= 0 on the open quadrant s,v > 0 exactly:

  (1) Let lc(s) = leading coefficient of f in v, disc(s) = disc_v(f), and
      f0(s) = f(s,0) (the v-trailing coefficient).  Put

          Crit = squarefree( lc * disc * f0 )   [monomials in s dropped].

  (2) By delineability (the standard CAD fact: on a connected set where the
      leading coefficient, the discriminant and the trailing coefficient are
      all nonvanishing, the real roots of f(s,.) are simple, stay bounded,
      and cannot cross v=0), the NUMBER of real roots of f(s,.) in v > 0 is
      constant on each connected component of (0,oo) \ Z(Crit).

  (3) So isolate the positive real roots r_1 < ... < r_k of Crit exactly and
      pick one RATIONAL sample point per component.  The samples are then
      verified exactly, by Sturm root counts of Crit, to lie one per
      component -- nothing here rests on the floats used to find them.

  (4) At each sample c, f(c,v) is a univariate rational polynomial: count its
      real roots in (0,oo) by Sturm.  If the count is 0 then f(c,.) has no
      zero there, so f has no zero on that whole component x (0,oo), which is
      connected -- hence f has constant sign there, equal to its sign at c.

  (5) If every component gives count 0 and positive sign, then f > 0 on a
      dense open subset of the quadrant, and f >= 0 on ALL of it by
      continuity.  Since stability requires Q > 0 STRICTLY, Q <= 0
      everywhere kills the class at every legal (beta,t).

Everything is integer/rational arithmetic: root isolation, Sturm sequences
and sign evaluations.  The output is a finite, checkable witness -- the
factored Crit, the sample rationals, and one root count per sample.
"""
import sys, time, pickle
import sympy as sp
from certs import Kmat, ek_list, hurwitz_minors

s, v = sp.symbols('s v', positive=True)
QUANTS = ['e1', 'e2', 'e3', 'e4', 'e5', 'D2', 'D3', 'D4']


def numerators(code):
    """(name, numer(Q)) for e1..e5, D2..D4; denominators are powers of s > 0."""
    K = Kmat(code)
    e = ek_list(K)
    out = []
    for name, q in zip(QUANTS, list(e) + list(hurwitz_minors(e))):
        num, den = sp.fraction(sp.cancel(sp.together(q)))
        dp = sp.Poly(den, s)
        assert dp.is_monomial and dp.LC() > 0, (code, name, den)
        out.append((name, sp.expand(num)))
    return out


def odd_part(f):
    """Strip even-multiplicity factors: f = (square) * odd_part, so
    sign(f) = sign(odd_part) wherever f != 0, and f >= 0 iff odd_part >= 0
    off the zero set of the squared part.

    This is what lets the procedure handle a whole CURVE of touching zeros
    (code 70118: -numer(D4) = 2*(...)^2*(all-positive polynomial)), where the
    naive root count on a slice sees a double root and reports a sign change.
    """
    coeff, facs = sp.factor_list(sp.expand(f))
    out = sp.Integer(1) * coeff
    squares = []
    for fac, m in facs:
        if m % 2:
            out *= fac
        if m > 1:
            squares.append((sp.expand(fac), m - m % 2))
    return sp.expand(out), squares


def critical_poly(f):
    """squarefree lc_v * disc_v * f(.,0), with s-monomial factors dropped."""
    P = sp.Poly(f, v)
    parts = [P.LC(), sp.discriminant(P, v), f.subs(v, 0)]
    crit = sp.Integer(1)
    for p in parts:
        if p == 0:
            return None                      # degenerate; f not v-regular
        for fac, _ in sp.factor_list(sp.expand(p))[1]:
            fp = sp.Poly(fac, s)
            if fp.degree() == 0 or fp.is_monomial:
                continue                     # constants and s^k: no root in s>0
            crit *= fac
    cp = sp.Poly(crit, s)
    return sp.Poly(cp.as_expr(), s) if cp.degree() == 0 else cp.sqf_part()


def components(crit):
    r"""Exact rational sample points, one per component of (0,oo) \ Z(crit).

    Candidates come from float root approximations; they are then VERIFIED by
    exact Sturm counts, so the floats only propose, never certify.
    """
    if crit is None or crit.degree() == 0:
        return [sp.Integer(1)], []
    roots = sorted((r for r in crit.real_roots() if r.is_positive),
                   key=lambda r: sp.re(r.evalf(40)))
    k = len(roots)
    assert crit.count_roots(0, sp.oo) == k, "root count disagreement"
    if k == 0:
        return [sp.Integer(1)], []

    def simplest_between(lo, hi, maxq=10**6):
        """The rational with the smallest denominator strictly inside (lo,hi).
        Keeps the published witness short enough to check by hand."""
        q = 1
        while q <= maxq:
            p = sp.floor(lo * q) + 1
            if p < hi * q:
                return sp.Rational(int(p), q)
            q += 1
        return sp.Rational(lo + hi, 2)

    for prec in (30, 60, 120, 240):
        approx = [sp.Rational(sp.nsimplify(sp.re(r.evalf(prec)), rational=True))
                  for r in roots]
        samples = ([simplest_between(sp.Integer(0), approx[0])] +
                   [simplest_between(approx[i], approx[i + 1]) for i in range(k - 1)] +
                   [sp.floor(approx[-1]) + 1])
        # exact verification: one root of crit strictly between consecutive samples,
        # none outside, and no sample is itself a root
        ok = (crit.count_roots(0, samples[0]) == 0 and
              crit.count_roots(samples[-1], sp.oo) == 0 and
              all(crit.count_roots(samples[i], samples[i + 1]) == 1
                  for i in range(k)) and
              all(crit.eval(c) != 0 for c in samples))
        if ok:
            return samples, roots
    raise RuntimeError("could not separate components at 240 digits")


def prove_nonpositive(f_num, verbose=False):
    """Decide numer(Q) <= 0 on s,v>0 by proving f = -numer(Q) >= 0 there.

    Returns (verdict, witness) with verdict in
      'nonpos-strict'  Crit has NO positive root, so the quadrant is a single
                       component and f > 0 on all of it: Q < 0 everywhere.
      'nonpos'         f > 0 off finitely many slices s = r_i, hence f >= 0 on
                       the whole quadrant by continuity: Q <= 0 everywhere,
                       with any equality confined to those slices (and to the
                       zero set of the squared part).  Still fatal, because
                       stability requires Q > 0 STRICTLY.
      'mixed'          f changes sign: Q > 0 somewhere.  No obstruction.
    """
    f_full = sp.expand(-f_num)
    f, squares = odd_part(f_full)
    strict = 'nonpos-strict' if not squares else 'nonpos'
    empty = {'crit_factors': [], 'crit_pos_roots': [], 'slices': [],
             'squares': squares, 'crit': sp.Integer(1)}

    free = f.free_symbols
    if not (free & {s, v}):                       # f is a nonzero constant
        return (strict if sp.Integer(f) > 0 else 'mixed'), empty
    if len(free & {s, v}) == 1:                   # f misses one variable
        x = (free & {s, v}).pop()
        g = sp.Poly(f, x)
        if g.count_roots(0, sp.oo) != 0:          # odd-multiplicity root => sign change
            return 'mixed', empty
        return (strict if g.eval(sp.Integer(1)) > 0 else 'mixed'), empty

    crit = critical_poly(f)
    if crit is None:
        return 'degenerate', {}
    samples, roots = components(crit)
    rows = []
    for c in samples:
        g = sp.Poly(f.subs(s, c), v)
        if g.is_zero:
            return 'mixed', {'reason': 'f vanishes identically on a slice', 's': c}
        nroots = g.count_roots(0, sp.oo)
        sign = sp.sign(g.eval(sp.Integer(1)))
        if sign == 0:
            sign = sp.sign(g.eval(sp.Rational(1, 3)))
        rows.append((c, nroots, int(sign)))
        if nroots != 0 or sign <= 0:
            return 'mixed', {'slices': rows, 'crit': crit.as_expr()}
    # 'strict' is only honest if nothing can vanish: no critical slice, and no
    # pulled-out square (70118's square DOES vanish on a curve in the quadrant,
    # at s > 6+sqrt(44)), so equality is attained there.
    return ('nonpos-strict' if not roots and not squares else 'nonpos'), {
        'crit_factors': [(sp.Poly(fa, s).degree(), m)
                         for fa, m in sp.factor_list(crit.as_expr())[1]],
        'crit_pos_roots': [float(sp.re(r.evalf(20))) for r in roots],
        'slices': rows,
        'squares': squares,
        'crit': crit.as_expr(),
    }


def selftest():
    """The procedure must be falsifiable: it has to say 'mixed' when the
    quantity really does go positive.  Signs below are for numer(Q), so the
    polynomial actually decided is f = -numer(Q)."""
    cases = [
        ('f = (s-v)^2  [>=0, touching curve v=s]',      -(s - v)**2,        'nonpos'),
        ('f = s+v+1    [>0 strictly]',                  -(s + v + 1),       'nonpos-strict'),
        ('f = -(s+v)   [<0 everywhere]',                 (s + v),           'mixed'),
        ('f = s*v-1    [both signs on the quadrant]',   -(s*v - 1),         'mixed'),
        ('f = Motzkin  [>=0, NOT a sum of squares]',
         -(s**4*v**2 + s**2*v**4 - 3*s**2*v**2 + 1),                        'nonpos'),
        ('f = s^2-2    [sign change at s=sqrt2]',       -(s**2 - 2),        'mixed'),
    ]
    ok = True
    for label, num, want in cases:
        got, _ = prove_nonpositive(num)
        flag = 'ok ' if got == want else 'FAIL'
        ok &= got == want
        print(f"  [{flag}] {label:48s} want={want:14s} got={got}")
    print("\nselftest", "PASSED" if ok else "FAILED")
    print("Note the Motzkin case: nonnegative on the quadrant but provably not a\n"
          "sum of squares, so this procedure decides strictly more than an SOS/SDP\n"
          "search can -- which is why it closes the two degenerate classes.")
    return ok


if __name__ == '__main__':
    if '--selftest' in sys.argv:
        sys.exit(0 if selftest() else 1)
    codes = [int(x) for x in sys.argv[1:]] or [70118, 74883, 76900, 76966, 79298]
    out = {}
    for code in codes:
        print(f"\n{'='*66}\ncode {code}", flush=True)
        t0 = time.time()
        got = None
        for name, num in numerators(code):
            verdict, w = prove_nonpositive(num)
            if verdict.startswith('nonpos'):
                print(f"  {name:3s}: {verdict}", flush=True)
                if w['squares']:
                    print(f"       squared factors pulled out (deg,even mult) = "
                          f"{[(sp.Poly(q, s, v).total_degree(), m) for q, m in w['squares']]}")
                print(f"       Crit factors (deg,mult) = {w['crit_factors']}")
                print(f"       positive roots of Crit  = "
                      f"{[round(r, 12) for r in w['crit_pos_roots']]}")
                print(f"       slices (sample s, #roots of f(s,.) in v>0, sign):")
                for c, nr, sg in w['slices']:
                    print(f"         s = {str(c):<28s} roots={nr}  sign={sg:+d}")
                got = (name, verdict, w)
                break
            else:
                print(f"  {name:3s}: mixed sign -- no obstruction here", flush=True)
        if got is None:
            print("  *** NO QUANTITY IS <= 0 EVERYWHERE -- class NOT closed ***")
        out[code] = (got[0], got[1], got[2]['crit_factors'],
                     got[2]['crit_pos_roots'],
                     [(str(c), nr, sg) for c, nr, sg in got[2]['slices']]) if got else None
        print(f"  [{time.time()-t0:.1f}s]", flush=True)

    print(f"\n{'='*66}\nSUMMARY")
    for code, g in out.items():
        print(f"  {code}: " + (f"{g[0]} {g[1]}" if g else "FAILED"))
    with open('cad_exact.pkl', 'wb') as fh:
        pickle.dump(out, fh)
