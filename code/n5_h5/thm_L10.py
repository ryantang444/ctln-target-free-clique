"""
THEOREM (closed form, 3 lines, any ambient size n, any h).

Let L = #1's in N (= number of non-edges) and P = #unordered pairs {a,b}
with N_ab = N_ba = 1 (mutual non-edges).  For K = I + beta N + t J on n=5,
the second elementary symmetric function of the eigenvalues is

    e2 = sum_{a<b} [ K_aa K_bb - K_ab K_ba ]
       = sum_{a<b} [ (1+t)^2 - (beta N_ab + t)(beta N_ba + t) ]
       = 10(1+2t) - beta^2 P - beta t L .                          (E2)

Hurwitz necessity gives e2 > 0.  Substituting beta = 2+s, t = (1+v)/s
(a bijection onto the legal region, s,v>0) and multiplying by s>0:

    s*e2 = -P s^3 - 4P s^2 + (10 - 4P - L) s + (20 - 2L) + (20 - 2L) v - L s v

Every coefficient is <= 0 as soon as  L >= 10  (then 20-2L <= 0 and
10-4P-L <= 0 too), and the  -L s v  term is strictly negative.  Hence

        L >= 10   ==>   e2 < 0 everywhere on the legal region
                  ==>   K is NEVER stable.

Combined with LEMMA C (h=5 permitted => every row of N nonzero => L >= 5):

        any n=5, h=5 counterexample must have  5 <= L <= 9.

This script verifies (E2) symbolically and the theorem by brute force.
"""
import numpy as np, sympy as sp
from itertools import combinations

n = 5
pairs = [(a, b) for a in range(n) for b in range(n) if a != b]
beta, t, s, v = sp.symbols('beta t s v', positive=True)

# --- symbolic verification of (E2) for a generic N ------------------------
Ns = sp.Matrix(n, n, lambda i, j: 0 if i == j else sp.Symbol(f'N{i}{j}'))
K = sp.eye(n) + beta * Ns + t * sp.ones(n, n)
e2 = sp.expand(sum(K[list(S), list(S)].det() for S in combinations(range(n), 2)))
Lsym = sum(Ns[i, j] for i in range(n) for j in range(n) if i != j)
Psym = sum(Ns[i, j] * Ns[j, i] for i in range(n) for j in range(n) if i < j)
claim = sp.expand(10 * (1 + 2 * t) - beta**2 * Psym - beta * t * Lsym)
print("(E2) verified symbolically for generic N:", sp.simplify(e2 - claim) == 0)

# --- the substituted polynomial and its coefficients ----------------------
Lv, Pv = sp.symbols('L P')
E2 = 10 * (1 + 2 * t) - beta**2 * Pv - beta * t * Lv
sub = sp.expand(sp.simplify((E2.subs({beta: 2 + s, t: (1 + v) / s})) * s))
print("\ns*e2 =", sp.collect(sub, [s, v]))
print("\ncoefficients of s^a v^b:")
for (a, bb), c in sp.Poly(sub, s, v).terms():
    print(f"   s^{a} v^{bb} : {sp.factor(c)}")

# --- brute force check of the theorem over all 2^20-1 nonzero N -----------
NG = 1 << len(pairs)
idx = np.arange(NG, dtype=np.uint32)
N_all = np.zeros((NG, n, n), dtype=np.int8)
for k, (a, b) in enumerate(pairs):
    N_all[:, a, b] = ((idx >> k) & 1).astype(np.int8)
L_arr = N_all.reshape(NG, -1).sum(axis=1)
nz = L_arr > 0
big = nz & (L_arr >= 10)
print(f"\nGraphs with L>=10: {big.sum()} of {nz.sum()} nonzero "
      f"({100*big.sum()/nz.sum():.1f}%)")

I5 = np.eye(n); J5 = np.ones((n, n))
worst = -np.inf; bad = 0
rng = np.random.default_rng(0)
for _ in range(400):
    b_ = float(np.exp(rng.uniform(np.log(2.0 + 1e-6), np.log(1e4))))
    vv = float(np.exp(rng.uniform(-14, 18)))
    tt = (1.0 + vv) / (b_ - 2.0)
    K = I5 + b_ * N_all[big].astype(np.float64) + tt * J5
    ev = np.linalg.eigvals(K)
    m = np.max(np.min(ev.real, axis=1))
    worst = max(worst, m)
print(f"brute force: max over all L>=10 graphs and 400 random legal (beta,t) of "
      f"min-real-part eigenvalue = {worst:+.6g}   (theorem says always < 0)")

h = np.load('h_arr.npy'); reps5 = np.load('reps_h5.npy')
LL = np.load('L_arr.npy')
print(f"\nh=5 classes with L>=10 (killed by this theorem): "
      f"{(LL[reps5]>=10).sum()} / {len(reps5)}")
print(f"h=5 classes with 5<=L<=9 (the surviving window): "
      f"{((LL[reps5]>=5)&(LL[reps5]<=9)).sum()}")
np.save('h5_killed_L10.npy', LL[reps5] >= 10)
