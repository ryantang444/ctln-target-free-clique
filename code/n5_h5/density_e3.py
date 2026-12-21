r"""
THE DENSITY BOUND PUSHED FROM e2 TO e3 -- a threshold HALF the size, at
every ambient n.  (RESULTS.md sec.10 item 3 / the handoff's "the one I'd
actually pursue".)

Background.  K = I + beta N + t J on n nodes; legal region beta>2, t>0,
t(beta-2)>1; e_k = k-th elementary symmetric function of the eigenvalues of
K = sum of the k x k principal minors.  Stability requires every e_k > 0, so
a single e_k that is <= 0 on the whole legal region kills the graph.

The e2 bound (already in the paper, sec.9.3) is

    e2 = C(n,2)(1 + 2t) - beta^2 P - beta t L ,        L >= C(n,2) ==> e2 < 0.

Since L <= n(n-1) = 2 C(n,2), that threshold sits at exactly half the
possible non-edges: "a stable full-support fixed point needs more than half
its directed edges present."  This script pushes the same idea to e3.

Step 1 -- a closed form for e3 at every n.  Because t J has rank one, every
principal minor is LINEAR in t (det(A + t 11^T) = det A + t 1^T adj(A) 1), so
e3 = A + tB with A, B free of t.  Expanding the 3x3 minors and summing:

    e3 = C(n,3) + beta^3 T - (n-2) beta^2 P
         + t [ 3C(n,3) - (n-2) beta L + beta^2 (sigma2 - n P) ]          (E3)

    L      = #{(a,b) : N_ab = 1}                  (non-edges, ordered)
    P      = #{{a,b} : N_ab = N_ba = 1}           (mutual non-edges)
    T      = tr(N^3)/3 = sum_{|S|=3} det N_S      (directed 3-cycles of
                                                   non-edges, per orientation)
    sigma2 = 1^T N^2 1 = sum_b (col sum)_b (row sum)_b   (2-paths of non-edges)

Note the t^2 and t^3 terms cancel identically -- a check on (E3) that the
script performs symbolically.

Step 2 -- the criterion.  Put beta = 2+s, t = (1+v)/s (a bijection onto the
legal region) and multiply by s > 0.  With Delta := sigma2 - nP, the
coefficients of s^i v^j in s*e3 are exactly

    s^4: T            s^3: 6T - (n-2)P         s^2: 12T - 4(n-2)P + Delta
    s^1: 8T - 4(n-2)P + C(n,3) - (n-2)L + 4Delta
    s^0: 3C(n,3) - 2(n-2)L + 4Delta
    v s^2: Delta      v s^1: -(n-2)L + 4Delta  v s^0: 3C(n,3) - 2(n-2)L + 4Delta

All of them are <= 0 (with one strictly < 0) exactly when T = 0, Delta <= 0 and
L is large enough; the binding constraint is the s^0 / v s^0 one.  Hence

    THEOREM (e3 density bound).  If the non-edge digraph has no directed
    3-cycle (T = 0) and sigma2 <= n P, then

        L >= (3C(n,3) + 4 Delta) / (2(n-2))        ==>   e3 < 0
                                                         on the whole legal region.

    Since Delta <= 0, it suffices that  L >= 3C(n,3)/(2(n-2)) = C(n,2)/2 :

        T = 0,  sigma2 <= nP,  L >= C(n,2)/2   ==>   e3 < 0  ==>  never stable.

    That is HALF the e2 threshold, at every n: n=5 gives L >= 5 instead of
    L >= 10, and n=6 gives L >= 8 instead of L >= 15.

Step 3 -- what it is worth, honestly.  The two side conditions are real
restrictions, and the script measures exactly how often they hold, how much
the criterion adds inside the n=5 funnel, and -- as a consistency check that
must pass -- confirms the criterion does NOT fire on Geneson's n=6
counterexample, which is genuinely stable.
"""
import sys
from itertools import combinations
import numpy as np
import sympy as sp

beta, t, s, v = sp.symbols('beta t s v', positive=True)


# ---------------------------------------------------------------- statistics
def stats(N):
    """(L, P, T, sigma2) for an integer/symbolic matrix N with zero diagonal."""
    n = N.shape[0]
    L = sum(N[i, j] for i in range(n) for j in range(n) if i != j)
    P = sum(N[i, j] * N[j, i] for i in range(n) for j in range(n) if i < j)
    T = sum(N[list(S), list(S)].det() for S in combinations(range(n), 3))
    N2 = N * N
    sigma2 = sum(N2[i, j] for i in range(n) for j in range(n))
    return L, P, T, sigma2


def e3_claim(n, L, P, T, sigma2):
    C3 = sp.binomial(n, 3)
    return (C3 + beta**3 * T - (n - 2) * beta**2 * P
            + t * (3 * C3 - (n - 2) * beta * L + beta**2 * (sigma2 - n * P)))


# ------------------------------------------- step 1: verify (E3) symbolically
def verify_identity(n):
    N = sp.Matrix(n, n, lambda i, j: 0 if i == j else sp.Symbol(f'N{i}_{j}'))
    K = sp.eye(n) + beta * N + t * sp.ones(n, n)
    e3 = sp.expand(sum(K[list(S), list(S)].det() for S in combinations(range(n), 3)))
    L, P, T, sigma2 = stats(N)
    diff = sp.expand(e3 - sp.expand(e3_claim(n, L, P, T, sigma2)))
    tdeg = sp.Poly(e3, t).degree()
    return sp.simplify(diff) == 0, tdeg


# ------------------------------------------- step 2: the coefficient criterion
def coefficient_table(n):
    """Coefficients of s^i v^j in s*e3 under beta=2+s, t=(1+v)/s, symbolically
    in L, P, T, Delta."""
    L_, P_, T_, D_ = sp.symbols('L P T Delta')
    C3 = sp.binomial(n, 3)
    # sigma2 - nP = Delta
    e3 = (C3 + beta**3 * T_ - (n - 2) * beta**2 * P_
          + t * (3 * C3 - (n - 2) * beta * L_ + beta**2 * D_))
    expr = sp.expand(sp.simplify((e3 * s).subs({beta: 2 + s, t: (1 + v) / s})))
    poly = sp.Poly(sp.expand(expr), s, v)
    return {(i, j): sp.expand(c)
            for (i, j), c in zip(poly.monoms(), poly.coeffs())}


def criterion(n, L, P, T, sigma2):
    """True iff every coefficient of s*e3 is <= 0 and one is < 0."""
    D = sigma2 - n * P
    C3 = sp.binomial(n, 3)
    m = n - 2
    cs = [T, 6 * T - m * P, 12 * T - 4 * m * P + D,
          8 * T - 4 * m * P + C3 - m * L + 4 * D,
          3 * C3 - 2 * m * L + 4 * D,
          D, -m * L + 4 * D, 3 * C3 - 2 * m * L + 4 * D]
    return all(c <= 0 for c in cs) and any(c < 0 for c in cs)


def threshold(n):
    """The L-threshold at Delta = 0: C(n,2)/2."""
    return sp.Rational(3 * sp.binomial(n, 3), 2 * (n - 2))


# --------------------------------------------------------------------- driver
if __name__ == '__main__':
    print("=" * 72)
    print("STEP 1  identity (E3), verified symbolically for a generic N")
    for n in (4, 5, 6, 7):
        ok, tdeg = verify_identity(n)
        print(f"  n={n}: (E3) exact = {ok};  degree of e3 in t = {tdeg} "
              f"(must be 1 -- tJ has rank one)")
        assert ok and tdeg == 1

    print("\nSTEP 2  coefficients of s*e3 in (s,v), symbolic in L,P,T,Delta")
    for n in (5, 6):
        print(f"  --- n={n} ---")
        for (i, j), c in sorted(coefficient_table(n).items(),
                                key=lambda kv: (-kv[0][1], -kv[0][0])):
            print(f"    s^{i} v^{j}: {c}")
    print("\n  thresholds  L >= 3C(n,3)/(2(n-2)) = C(n,2)/2 :")
    for n in range(4, 11):
        print(f"    n={n:2d}:  e3 needs L >= {float(threshold(n)):5.1f}"
              f"   (e2 needs L >= {int(sp.binomial(n,2)):3d})"
              f"   out of L <= {n*(n-1)}")

    print("\nSTEP 3  brute-force check of the criterion")
    # n=5: all 2^20-1 nonzero N.  Verify that whenever the criterion fires,
    # e3 really is < 0 at a spread of legal points; and tally coverage.
    n = 5
    pairs = [(a, b) for a in range(n) for b in range(n) if a != b]
    P_idx = {(a, b): k for k, (a, b) in enumerate(pairs)}
    codes = np.arange(1, 1 << 20, dtype=np.int64)
    bits = ((codes[:, None] >> np.arange(20)[None, :]) & 1).astype(np.int8)
    Nall = np.zeros((len(codes), n, n), dtype=np.int8)
    for k, (a, b) in enumerate(pairs):
        Nall[:, a, b] = bits[:, k]
    L = Nall.sum(axis=(1, 2)).astype(np.int64)
    P = np.einsum('kij,kji->k', Nall, Nall) // 2
    N2 = np.einsum('kij,kjl->kil', Nall, Nall)
    sigma2 = N2.sum(axis=(1, 2)).astype(np.int64)
    N3 = np.einsum('kij,kjl->kil', N2, Nall)
    T = np.trace(N3, axis1=1, axis2=2).astype(np.int64) // 3
    D = sigma2 - n * P
    m = n - 2
    C3 = 10
    fires = ((T == 0) & (D <= 0) &
             (3 * C3 - 2 * m * L + 4 * D <= 0) &
             (8 * T - 4 * m * P + C3 - m * L + 4 * D <= 0) &
             (12 * T - 4 * m * P + D <= 0) &
             (6 * T - m * P <= 0) & (-m * L + 4 * D <= 0))
    e2_fires = L >= 10
    print(f"  n=5: e3 criterion fires on {fires.sum():,} of 1,048,575 graphs")
    print(f"       e2 criterion (L>=10) fires on {e2_fires.sum():,}")
    print(f"       e3 fires where e2 does NOT: {(fires & ~e2_fires).sum():,}")
    print(f"       union: {(fires | e2_fires).sum():,} "
          f"({100*(fires|e2_fires).sum()/1048575:.1f}%)")

    # soundness: on a random subset of firing graphs, e3 must really be < 0
    rng = np.random.default_rng(20261207)
    idx = rng.choice(np.flatnonzero(fires), size=min(200, int(fires.sum())),
                     replace=False)
    bad = 0
    for i in idx:
        Nm = sp.Matrix(Nall[i].tolist())
        L_, P_, T_, s2_ = stats(Nm)
        f = sp.lambdify((beta, t), e3_claim(n, L_, P_, T_, s2_), 'math')
        for b in (2.01, 2.5, 3.0, 10.0, 1e3):
            for tt in (1.01 / (b - 2), 1.0, 10.0, 1e4):
                if tt * (b - 2) <= 1:
                    continue
                if f(b, tt) >= 0:
                    bad += 1
    print(f"  soundness: {len(idx)} firing graphs x legal points, "
          f"e3 >= 0 violations = {bad}")
    assert bad == 0

    # independent check of (E3) against true minors on random graphs
    worst = 0
    for i in rng.choice(len(codes), size=40, replace=False):
        Nm = sp.Matrix(Nall[i].tolist())
        K = sp.eye(n) + beta * Nm + t * sp.ones(n, n)
        e3_true = sp.expand(sum(K[list(S), list(S)].det()
                                for S in combinations(range(n), 3)))
        L_, P_, T_, s2_ = stats(Nm)
        worst = max(worst, 0 if sp.expand(e3_true - e3_claim(n, L_, P_, T_, s2_)) == 0 else 1)
    print(f"  (E3) vs true 3x3 minors on 40 random n=5 graphs: "
          f"{'all exact' if worst == 0 else 'MISMATCH'}")
    assert worst == 0

    # how often do the side conditions hold at all?
    print(f"  side conditions on all n=5 graphs: T=0 on {(T==0).sum():,}; "
          f"Delta<=0 on {(D<=0).sum():,}; both on {((T==0)&(D<=0)).sum():,}")

    print("\nSTEP 4  inside the n=5 funnel")
    try:
        # perm_union.npy is a boolean mask over the 9,607 class representatives
        # in reps.npy (the union of the exact and float permittedness results).
        mask = np.load('perm_union.npy')
        reps = np.load('reps.npy').astype(np.int64)
        perm_codes = reps[mask]
        print(f"  class representatives: {len(reps):,};  "
              f"ever permitted at some beta>2: {len(perm_codes):,}")
        f3 = fires[perm_codes - 1]          # codes run 1..2^20-1 at index code-1
        f2 = e2_fires[perm_codes - 1]
        print(f"  of the permitted classes, e3 kills {f3.sum()}, "
              f"e2 (L>=10) kills {f2.sum()}, union {(f3 | f2).sum()}, "
              f"left over {len(perm_codes) - (f3 | f2).sum()}")
        print(f"  e3 kills {(f3 & ~f2).sum()} permitted classes that e2 does not "
              f"(the funnel's stage B leaves {len(perm_codes) - f2.sum()})")
    except FileNotFoundError as ex:
        print(f"  (skipped: {ex})")

    print("\nSTEP 5  consistency: Geneson's n=6 counterexample must SURVIVE")
    NG = sp.Matrix([[0, 0, 0, 0, 1, 1],
                    [0, 0, 0, 0, 0, 1],
                    [0, 0, 0, 0, 0, 1],
                    [1, 1, 0, 0, 1, 0],
                    [0, 0, 1, 1, 0, 0],
                    [0, 0, 0, 1, 1, 0]])
    L_, P_, T_, s2_ = stats(NG)
    D_ = s2_ - 6 * P_
    print(f"  Geneson n=6: L={L_}, P={P_}, T={T_}, sigma2={s2_}, Delta={D_}")
    print(f"    e2 threshold C(6,2)=15 -> fires? {L_ >= 15}")
    print(f"    e3 side conditions: T=0? {T_ == 0}   Delta<=0? {D_ <= 0}")
    fired = criterion(6, L_, P_, T_, s2_)
    print(f"    e3 criterion fires? {fired}   (MUST be False -- the graph is "
          f"genuinely stable)")
    assert not fired
    print(f"    => the structural reason it escapes: its non-edge digraph "
          f"contains {T_} directed 3-cycle(s)")

    print("\nALL CHECKS PASSED")
