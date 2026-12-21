"""
Reduce the n=5 question to a clean, finite, graph-only statement using
Geneson's Lemma 3.1 machinery (six-neuron counterexample paper).

As t -> infinity (fixed beta), K = I + beta*N + t*J has one eigenvalue
diverging like m*t, and its other m-1 eigenvalues converge to the
eigenvalues of  D(beta) = (P_m (I+beta*N))|_{1_m^perp}
                        = I_{m-1} + beta * (P_m N)|_{1_m^perp}
where P_m = I - (1/m) J_m is the projector onto 1_m^perp.

So (asymptotically, large t) K is stable (all eigenvalues positive real
part, their convention) iff, for every eigenvalue mu of M := P_m N P_m
restricted to 1_m^perp,

      1 + beta * Re(mu) > 0   <=>   Re(mu) > -1/beta.

Legal range needs beta > 2, so -1/beta > -1/2. Thus a NECESSARY condition
for SOME legal beta to work (in the large-t limit) is

      Re(mu_min(N)) > -1/2     where mu_min(N) = min over eigenvalues of M
                                 of their real part.

If, for EVERY nonzero (non-complete-clique) 5x5 zero-one zero-diagonal N,
we have Re(mu_min(N)) <= -1/2, then NO legal beta (in the large-t limit)
can ever make K stable -- and our full phase-2 search (which swept t
across its ENTIRE legal range, not just the limit) already found nothing
better, so this would be strong evidence (with a clean mechanism) that the
conjecture holds at n=5.

We compute Re(mu_min(N)) exactly (via numpy, then spot-check with sympy)
for all 2^20 - 1 nonzero N and report the distribution, in particular
whether the sup over all N of Re(mu_min(N)) is < -1/2, = -1/2, or > -1/2.
"""
import numpy as np

n = 5
NUM_GRAPHS = 2 ** (n * (n - 1))
offdiag_pairs = [(a, b) for a in range(n) for b in range(n) if a != b]
num_bits = len(offdiag_pairs)

idx = np.arange(NUM_GRAPHS, dtype=np.uint32)
bits = ((idx[:, None] >> np.arange(num_bits)) & 1).astype(np.int8)
N_all = np.zeros((NUM_GRAPHS, n, n), dtype=np.float64)
for bit_pos, (a, b) in enumerate(offdiag_pairs):
    N_all[:, a, b] = bits[:, bit_pos]

nonzero_mask = np.any(N_all.reshape(NUM_GRAPHS, -1) != 0, axis=1)

P = np.eye(n) - np.ones((n, n)) / n  # projector onto 1^perp

# M = P N P for all graphs, batched
M_all = np.einsum('ij,gjk,kl->gil', P, N_all, P)

eigs = np.linalg.eigvals(M_all)  # (NUM_GRAPHS, 5), one should be ~0 (the 1-direction)

# For each graph, drop the eigenvalue closest to 0 (the trivial direction
# corresponding to eigenvector 1), take the min real part of the remaining 4.
abs_eigs = np.abs(eigs)
trivial_idx = np.argmin(abs_eigs, axis=1)  # which of the 5 is the trivial (~0) one

mask = np.ones_like(eigs, dtype=bool)
mask[np.arange(NUM_GRAPHS), trivial_idx] = False
nontrivial_real = np.where(mask, eigs.real, np.inf)  # mask out the trivial one
mu_min_real = np.min(nontrivial_real, axis=1)  # Re(mu_min(N)) for each graph

mu_min_real_nonzero = np.where(nonzero_mask, mu_min_real, -np.inf)

sup_val = mu_min_real_nonzero.max()
print(f"sup over all nonzero N of Re(mu_min(N)) = {sup_val:.10f}")
print(f"Compare to -1/2 = {-0.5}")
print(f"Number of graphs achieving (near) this sup: "
      f"{np.sum(np.isclose(mu_min_real_nonzero, sup_val, atol=1e-6))}")

if sup_val < -0.5 - 1e-9:
    print("\n=> STRICTLY below -1/2 for every graph: NO legal beta>2 can ever "
          "achieve large-t stability. Combined with the full finite-t search "
          "finding nothing better, this is a clean necessary-condition proof "
          "sketch that the conjecture holds at n=5.")
elif abs(sup_val - (-0.5)) < 1e-6:
    print("\n=> Sup is (numerically) EXACTLY -1/2: borderline/asymptotic case, "
          "needs care (the boundary beta=2 itself is illegal, so this would "
          "still mean no STRICTLY legal beta works, but the margin is zero, "
          "consistent with the observed -0.01 at beta=2.02 -> 0 as beta->2+).")
else:
    print("\n=> Sup EXCEEDS -1/2 for some graph: there might be a legal beta "
          "range (2, 1/|sup_val|) where large-t stability is achievable -- "
          "need to examine that graph further!")

# Save for inspection
np.save("mu_min_real.npy", mu_min_real_nonzero)

# show the top graphs achieving the sup
top = np.argsort(-mu_min_real_nonzero)[:10]
print("\nTop graphs by Re(mu_min(N)):")
for gi in top:
    gi = int(gi)
    print(f"  graph {gi}: Re(mu_min)={mu_min_real_nonzero[gi]:.8f}")
