r"""
RE-CHECK of n5_search/search_n5_largebeta.py for the large-t floating-point
failure mode, as RESULTS.md sec.8.3 and STATUS.md's banner both demand before
its result is quoted anywhere.

The failure mode.  K = I + beta N + t J.  Once t is large enough that the O(1)
part falls below double precision against t*J, np.linalg.eigvals returns
garbage; dense_scan.py pushed t to ~1e15 and got a margin of exactly +1.0 for
EVERY class, h=2 included -- a fake counterexample everywhere.

Four things are checked here.

1. t-RANGE.  Reconstruct the exact (beta, t) grid that search_n5_largebeta.py
   visits and report the largest t it ever uses.  Its t-ceiling is
   t_q3 = 3/(beta-4), which SHRINKS as beta grows, so the sweep may never go
   anywhere near the danger zone -- this measures that instead of assuming it.

2. DOUBLE vs 50-DIGIT.  For a sample of permitted classes, recompute the
   stability margin min Re spec(K) in 50-digit mpmath at the same (beta,t) and
   compare with float64.  A disagreement is the failure mode showing up.

3. THE PERMITTEDNESS CUTOFF.  The script keeps a graph only if every entry of
   x = (I+beta N)^-1 1 exceeds EPS_POS = 1e-9.  At beta = 20000 the positive
   entries are themselves small, so a fixed absolute cutoff could silently
   DROP permitted graphs -- a coverage gap of the same kind the script was
   written to close.  Count how many entries land near the cutoff.

4. WHAT STILL RESTS ON IT.  Nothing should: the same conclusion now follows
   from exact results (Lemma B's t-free eigenvalue, the L>=10 theorem, exact
   permittedness).  Printed explicitly at the end.
"""
import numpy as np
import sympy as sp
import mpmath as mp

mp.mp.dps = 50
n = 5
pairs = [(a, b) for a in range(n) for b in range(n) if a != b]
BETA_GRID = [4.5, 5, 6, 8, 10, 15, 20, 30, 50, 75, 100, 200, 500, 1000, 5000, 20000]
I5, J5 = np.eye(n), np.ones((n, n))
rng = np.random.default_rng(20261207)


def Nmat(code):
    N = np.zeros((n, n))
    for k, (a, b) in enumerate(pairs):
        if (code >> k) & 1:
            N[a, b] = 1.0
    return N


def t_grid_for(beta):
    """Exactly the grid search_n5_largebeta.py builds for this beta."""
    t_min = 1.0 / (beta - 2.0)
    t_q3 = 3.0 / (beta - 4.0) if beta > 4 else t_min * 2000 + 2000
    t_hi = max(t_min * 1.02, min(t_q3 * 0.999, t_min * 5000 + 5000))
    if t_hi <= t_min * 1.001:
        return np.array([])
    return np.geomspace(t_min * 1.001, t_hi, 50)


# the only graphs that can matter: the classes that are permitted at some beta
reps = np.load('reps.npy').astype(np.int64)
perm = reps[np.load('perm_union.npy')]
print(f"scanning the {len(perm)} ever-permitted class representatives "
      f"(the rest are excluded exactly, by permittedness)\n")

print("=" * 74)
print("1. the t-range search_n5_largebeta.py actually visits")
tmax = 0.0
for beta in BETA_GRID:
    tg = t_grid_for(beta)
    if tg.size == 0:
        print(f"  beta={beta:>7}: empty window")
        continue
    tmax = max(tmax, tg.max())
    print(f"  beta={beta:>7}: t in [{tg.min():.4g}, {tg.max():.4g}]   "
          f"max |t*J| / 1 = {tg.max():.4g}")
print(f"\n  LARGEST t over the whole sweep: {tmax:.6g}")
print(f"  danger threshold (where the O(1) part is lost in float64): "
      f"t ~ 1/eps ~ {1/np.finfo(float).eps:.3g}")
print(f"  margin of safety: {(1/np.finfo(float).eps)/tmax:.3g}x  -> "
      f"{'SAFE' if tmax < 1e10 else 'NOT SAFE'}")

print("\n" + "=" * 74)
print("2. float64 vs 50-digit mpmath on the margin, at the sweep's own points")
sample = rng.choice(perm, size=40, replace=False)
worst = (0.0, None)
worst_rel = 0.0
for beta in BETA_GRID:
    tg = t_grid_for(beta)
    if tg.size == 0:
        continue
    ts = [tg[0], tg[len(tg) // 2], tg[-1]]
    for code in sample:
        N = Nmat(int(code))
        for tt in ts:
            K = I5 + beta * N + tt * J5
            m_f = float(np.min(np.linalg.eigvals(K).real))
            # high-precision reference: build the characteristic polynomial over
            # the RATIONALS (beta, t are dyadic, so Rational(float) is exact) and
            # root-find it at 50 digits.  More robust than mp.eig, which fails to
            # converge on some of these matrices.
            Ke = sp.Matrix(n, n, lambda i, j: (sp.Integer(1) if i == j else 0)
                           + sp.Rational(beta) * sp.Integer(int(N[i, j]))
                           + sp.Rational(tt))
            cp = Ke.charpoly()
            coeffs = [mp.mpf(sp.Rational(c).p) / mp.mpf(sp.Rational(c).q)
                      for c in cp.all_coeffs()]
            ev = mp.polyroots(coeffs, maxsteps=400, extraprec=400)
            m_m = min(mp.re(z) for z in ev)
            d = abs(mp.mpf(m_f) - m_m)
            rel = d / max(abs(m_m), mp.mpf(1))
            if d > worst[0]:
                worst = (float(d), (beta, tt, int(code)))
            worst_rel = max(worst_rel, float(rel))
print(f"  {len(sample)} classes x {len(BETA_GRID)} betas x 3 t-values")
print(f"  worst absolute disagreement: {worst[0]:.3g}  at "
      f"beta={worst[1][0]}, t={worst[1][1]:.4g}, code={worst[1][2]}")
print(f"  worst RELATIVE disagreement: {worst_rel:.3g}  -> "
      f"{'float64 is reliable here' if worst_rel < 1e-6 else 'FLOAT64 UNRELIABLE'}")

print("\n" + "=" * 74)
print("3. the EPS_POS = 1e-9 permittedness cutoff")
EPS_POS = 1e-9
print(f"  {'beta':>8}  {'permitted':>10}  {'min positive x entry':>22}  "
      f"{'in (0,1e-9)':>12}  {'in (0,1e-6)':>12}")
flagged = 0
for beta in BETA_GRID:
    xs = []
    near9 = near6 = npermit = 0
    for code in perm:
        N = Nmat(int(code))
        x = np.linalg.solve(I5 + beta * N, np.ones(n))
        mn = x.min()
        if mn > EPS_POS:
            npermit += 1
        if 0 < mn <= 1e-9:
            near9 += 1
        if 0 < mn <= 1e-6:
            near6 += 1
        if mn > 0:
            xs.append(mn)
    flagged += near9
    print(f"  {beta:>8}  {npermit:>10}  {min(xs) if xs else float('nan'):>22.6g}"
          f"  {near9:>12}  {near6:>12}")
print(f"\n  class-instances dropped by the 1e-9 cutoff: {flagged}")
print(f"  -> {'the cutoff costs nothing' if flagged == 0 else 'THE CUTOFF DROPS GRAPHS'}")

if flagged:
    print("\n3b. are the dropped graphs REALLY permitted?  (exact rational check)")
    beta_big = 20000
    dropped = []
    for code in perm:
        N = Nmat(int(code))
        x = np.linalg.solve(I5 + beta_big * N, np.ones(n))
        if 0 < x.min() <= EPS_POS:
            dropped.append(int(code))
    bad = 0
    for code in dropped:
        Nm = sp.Matrix(n, n, lambda i, j: int(Nmat(code)[i, j]))
        M = sp.eye(n) + sp.Integer(beta_big) * Nm
        x = M.solve(sp.ones(n, 1))                 # exact rational solve
        if not all(xi > 0 for xi in x):
            bad += 1
    print(f"  at beta={beta_big}: {len(dropped)} classes fall under the cutoff; "
          f"exact arithmetic says {len(dropped)-bad} of them ARE permitted "
          f"(x = (I+beta N)^-1 1 > 0 entrywise)")
    print(f"  smallest exact entry among them: "
          f"{min(min(float(xi) for xi in (sp.eye(n) + sp.Integer(beta_big) * sp.Matrix(n, n, lambda i, j: int(Nmat(c)[i, j]))).solve(sp.ones(n, 1))) for c in dropped[:40]):.3g}")
    print(f"  => search_n5_largebeta.py NEVER TESTED these {len(dropped)} classes "
          f"at beta={beta_big}.  The script written to close a coverage gap has a\n"
          f"     coverage gap of its own: an ABSOLUTE 1e-9 cutoff on x, whose "
          f"entries decay like 1/beta^k.\n"
          f"     Nothing in the paper rests on it (see 4), but it must not be "
          f"quoted as having closed the beta>4 gap.")

print("\n" + "=" * 74)
print("4. does anything still rest on this script?")
print("""  No.  Its conclusion (no n=5 counterexample at large beta) is now a
  corollary of exact results that use no floating point at all:
    * permittedness is t-free and exactly decidable (Lemma A), so only the
      707 classes scanned above can ever be fixed points;
    * L >= 10 forces e2 < 0 on the WHOLE legal region (closed form), and
      L >= C(n,2)/2 does the same via e3 when T=0 and sigma2 <= nP;
    * Lemma B gives an exact t-free eigenvalue 1+beta*mu, so the 1-beta/2 cap
      the script reports numerically is a theorem, not a measurement.
  The script is therefore corroboration, not evidence, and the paper quotes it
  as such.""")
