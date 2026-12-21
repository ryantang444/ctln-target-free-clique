"""
LEMMA C (new, closed-form, no computation).  Let M = I + beta*N, beta > 1.
Write R_i = {j : N_ij = 1} (the "in-nonneighbours" of i) and
d_j = #{i : N_ij = 1} (column sum of N).  A full-support fixed point exists
("N is permitted") iff there is x>0 with Mx = 1, i.e.

        x_i = 1 - beta * sum_{j in R_i} x_j   > 0     for every i.       (*)

(a) If R_i is nonempty then every j in R_i has beta*x_j < 1, i.e. x_j < 1/beta.
(b) If R_i is EMPTY then (*) gives x_i = 1 exactly.
(c) Combining: suppose row i of N is zero (R_i empty) but column i is nonzero,
    i.e. N_{i'i} = 1 for some i'.  Then i in R_{i'}, so by (a) x_i < 1/beta < 1,
    contradicting x_i = 1 from (b).  Hence NOT permitted.

  => For every index i:   row_i(N) = 0  ==>  col_i(N) = 0.
  => i.e. a zero row forces i to be ISOLATED in N (a hub vertex).

CONSEQUENCE FOR h=5 (no isolated index at all): every row of N must be
nonzero, so L = sum_i |R_i| >= 5.  This kills every h=5 class with L <= 4
outright, in closed form, for every beta>1 and every t -- the 3 classes at
L=3 and the 34 at L=4.

This script checks (c) against brute force over ALL 2^20-1 nonzero N.
"""
import numpy as np

n = 5
pairs = [(a, b) for a in range(n) for b in range(n) if a != b]
NG = 1 << len(pairs)
idx = np.arange(NG, dtype=np.uint32)
N_all = np.zeros((NG, n, n), dtype=np.int8)
for k, (a, b) in enumerate(pairs):
    N_all[:, a, b] = ((idx >> k) & 1).astype(np.int8)

rowz = ~np.any(N_all != 0, axis=2)    # (NG,5) row i is zero
colnz = np.any(N_all != 0, axis=1)    # (NG,5) col i is nonzero
violates = np.any(rowz & colnz, axis=1)   # Lemma C says: never permitted
L = N_all.reshape(NG, -1).sum(axis=1)
nz = L > 0

I5 = np.eye(n); o5 = np.ones(n)
print("Brute-force test of Lemma C over all 2^20-1 nonzero N, at several beta:")
for beta in (1.001, 1.5, 2.0001, 2.5, 7.0, 100.0, 1e4):
    x = np.linalg.solve(I5 + beta * N_all.astype(np.float64), o5)
    perm = np.all(x > 1e-12, axis=1) & nz
    bad = perm & violates
    print(f"  beta={beta:>9.4g}: permitted={perm.sum():>7d}   "
          f"permitted AND violating Lemma C = {bad.sum()}  "
          f"{'OK' if bad.sum()==0 else '*** LEMMA C FALSE ***'}")

# consequence for h=5
h = np.load('h_arr.npy')
m5 = nz & (h == 5)
print(f"\nAmong h=5 graphs: {m5.sum()} total; "
      f"{(m5 & violates).sum()} have a zero row (killed by Lemma C); "
      f"{(m5 & ~violates).sum()} survive.")
print("Lemma C => for h=5, every row of N nonzero => L>=5.  Observed min L among "
      f"h=5 survivors: {L[m5 & ~violates].min()}  (vs min L overall at h=5: {L[m5].min()})")

reps5 = np.load('reps_h5.npy')
Lr = np.load('L_arr.npy')
viol_r = violates[reps5]
print(f"\nh=5 isomorphism classes: {len(reps5)};  killed by Lemma C: {viol_r.sum()};"
      f"  remaining: {(~viol_r).sum()}")
import collections
print("  remaining by L:", dict(sorted(collections.Counter(int(Lr[c]) for c in reps5[~viol_r]).items())))
np.save('h5_killed_lemmaC.npy', viol_r)
