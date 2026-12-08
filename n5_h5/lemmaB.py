"""
LEMMA B (the real content of the "cycle trick", stated t-free and h-free):

  If a is a left eigenvector of N with eigenvalue mu and  sum(a) = 0, then
        a' K  =  a'(I + beta N + t J)  =  a' + beta*mu*a' + t*(a'1)1'
              =  (1 + beta*mu) a'      for EVERY t.
  So 1+beta*mu is an EXACT eigenvalue of K at every t.  If Re(mu) < -1/beta
  the graph is unstable at every legal t.  Because beta>2 always, any
  eigenvector with sum(a)=0 and Re(mu) <= -1/2 kills the graph outright.

  For mu != 0, sum(a)=0 is equivalent to a being orthogonal to the row-sum
  vector N*1, since sum(a) = a'1 = (1/mu) a'(N 1).

This script (i) verifies Lemma B numerically against exact eigenvalues of K,
(ii) measures how much of h=5 it closes.
"""
import numpy as np

n = 5
pairs = [(a, b) for a in range(n) for b in range(n) if a != b]

def mat(code):
    N = np.zeros((n, n))
    for k, (a, b) in enumerate(pairs):
        if (code >> k) & 1:
            N[a, b] = 1.0
    return N

reps = np.load('reps_h5.npy')
L = np.load('L_arr.npy')

# ---- (i) verification of Lemma B on random cases -------------------------
rng = np.random.default_rng(0)
worst = 0.0
for code in rng.choice(reps, 300, replace=False):
    N = mat(int(code))
    w, V = np.linalg.eig(N.T)              # columns of V are left eigvecs of N
    for j in range(n):
        a = V[:, j]
        if abs(a.sum()) > 1e-10:
            continue
        for beta in (2.3, 7.0, 500.0):
            for t in (0.4, 3.0, 1e4):
                K = np.eye(n) + beta * N + t * np.ones((n, n))
                ev = np.linalg.eigvals(K)
                pred = 1 + beta * w[j]
                worst = max(worst, float(np.min(np.abs(ev - pred))))
print(f"(i) Lemma B: max distance from predicted 1+beta*mu to the nearest true "
      f"eigenvalue of K, over all sampled (graph, eigvec, beta, t): {worst:.3e}")

# ---- (ii) coverage over all h=5 classes ---------------------------------
TOL = 1e-9
killed_half = np.zeros(len(reps), dtype=bool)   # exists a: sum(a)=0, Re(mu)<=-1/2
best_remu   = np.full(len(reps), np.inf)        # min Re(mu) over admissible a
for i, code in enumerate(reps):
    N = mat(int(code))
    w, V = np.linalg.eig(N.T)
    adm = [w[j] for j in range(n) if abs(V[:, j].sum()) < 1e-8]
    if adm:
        best_remu[i] = min(z.real for z in adm)
        if best_remu[i] <= -0.5 + 1e-12:
            killed_half[i] = True

print(f"\n(ii) h=5 classes: {len(reps)}")
print(f"     with SOME admissible eigenvector (sum(a)=0):      "
      f"{np.isfinite(best_remu).sum()}")
print(f"     killed outright by Re(mu) <= -1/2 (all beta>2, all t): "
      f"{killed_half.sum()}  ({100*killed_half.mean():.1f}%)")
rem = ~killed_half
print(f"     REMAINING: {rem.sum()}")
import collections
print("     remaining by L:",
      dict(sorted(collections.Counter(int(L[c]) for c in reps[rem]).items())))
np.save('h5_killed_lemmaB.npy', killed_half)
np.save('h5_best_remu.npy', best_remu)

# how many are killed by the weaker, beta-dependent threshold Re(mu) < -1/beta
# for beta just above 2 (the hardest corner): that IS the -1/2 threshold.
fin = best_remu[np.isfinite(best_remu)]
if fin.size:
    print(f"\n     distribution of min Re(mu) over admissible eigenvectors: "
          f"min={fin.min():.4f}  median={np.median(fin):.4f}  max={fin.max():.4f}")
