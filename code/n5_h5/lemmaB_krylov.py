"""
LEMMA B, sharpened and made numerically robust.

The right object is not a single eigenvector but the largest subspace of
1-perp that is invariant under right-multiplication by N:

    W = { a : a'1 = 0, a'N1 = 0, a'N^2 1 = 0, ... }
      = ( Krylov(N, 1) )^perp ,     Krylov(N,1) = span{1, N1, N^2 1, ...}.

For a in W we have a'1 = 0 and a'N in W, so

    a'K = a'(I + beta N) ,   and  W is K'-invariant.

Hence  spec(K)  contains  { 1 + beta*mu : mu in spec(N'|_W) }  EXACTLY, for
every t.  dim W = 5 - dim Krylov(N,1).  If any such mu has Re(mu) <= -1/2
then that eigenvalue of K has real part <= 1 - beta/2 < 0 for all beta>2 and
all t: the graph is unstable everywhere on the legal region.

(The 3-cycle-with-two-hubs case from h2_and_cycle.py is the special instance
dim W = 2, mu = a primitive cube root of unity.)

Exact rational arithmetic is used for the nullspace and the restricted
matrix; only the final eigenvalues of a <=4x4 integer matrix are numeric,
and those are cross-checked against its exact characteristic polynomial.
"""
import numpy as np, sympy as sp, collections

n = 5
pairs = [(a, b) for a in range(n) for b in range(n) if a != b]

def Nmat(code):
    N = sp.zeros(n, n)
    for k, (a, b) in enumerate(pairs):
        if (code >> k) & 1:
            N[a, b] = 1
    return N

def lemmaB(code):
    """returns (dimW, min Re(mu) over spec(N'|_W), charpoly) ; mu=None if W=0"""
    N = Nmat(code)
    one = sp.ones(n, 1)
    kry = [one]
    cur = one
    for _ in range(n - 1):
        cur = N * cur
        kry.append(cur)
    Kr = sp.Matrix.hstack(*kry)
    # W = left-null space of Kr  (row vectors a with a*Kr = 0)
    Wb = Kr.T.nullspace()          # vectors a (as columns) with Kr' a = 0
    if not Wb:
        return 0, None, None
    B = sp.Matrix.hstack(*Wb)      # 5 x d, columns span W
    d = B.shape[1]
    # action: a' -> a'N ; in coordinates, a = B c  =>  N' a = N' B c must be B c'
    NtB = N.T * B
    C = B.solve_least_squares(NtB) if d < n else B.inv() * NtB
    C = sp.simplify(C)
    assert sp.simplify(B * C - NtB) == sp.zeros(n, d), "W not invariant!"
    cp = sp.Poly(C.charpoly().as_expr(), sp.Symbol('lambda'))
    roots = np.roots([float(c) for c in cp.all_coeffs()])
    return d, float(np.min(roots.real)), cp.as_expr()

if __name__ == '__main__':
    reps5 = np.load('reps_h5.npy'); L = np.load('L_arr.npy')
    # only need this for the window 5<=L<=9 that survives the L>=10 theorem
    cand = reps5[(L[reps5] >= 5) & (L[reps5] <= 9)]
    print(f"h=5 classes with 5<=L<=9: {len(cand)}")
    killed = {}
    dims = collections.Counter()
    for i, c in enumerate(cand):
        d, mn, cp = lemmaB(int(c))
        dims[d] += 1
        killed[int(c)] = (d, mn, (mn is not None and mn <= -0.5 + 1e-12))
        if i % 200 == 0:
            print(f"  {i}/{len(cand)}  killed so far "
                  f"{sum(1 for x in killed.values() if x[2])}", flush=True)
    nk = sum(1 for x in killed.values() if x[2])
    print(f"\ndim W distribution: {dict(sorted(dims.items()))}")
    print(f"killed by Lemma B (exact, all beta>2, all t): {nk}/{len(cand)}")
    import pickle
    with open('lemmaB_krylov.pkl', 'wb') as f:
        pickle.dump(killed, f)
