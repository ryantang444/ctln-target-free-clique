"""
Corrected version: for the asymptotic (large-t) stability condition to be
RELEVANT, the graph must actually be "permitted" for the SAME beta (Lemma
2.1: permitted-ness of K=C+tJ depends only on C=I+beta*N, not on t). So we
must restrict the Re(mu_min(N)) analysis to graphs that are permitted at
the relevant beta, not all nonzero N indiscriminately.

For each beta in a grid over (2,4) [[still bounded by 4 to stay inside the
known-unresolved q<3 window]], compute:
  - the permitted mask at this beta (via C = I+beta*N, same as phase 1)
  - among PERMITTED graphs only, the max of Re(mu_min(N)) (same eigenvalue
    computation as before)
  - compare beta*Re(mu_min) to -1 (i.e. check if 1+beta*Re(mu_min) > 0)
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

P = np.eye(n) - np.ones((n, n)) / n
M_all = np.einsum('ij,gjk,kl->gil', P, N_all, P)
eigs_M = np.linalg.eigvals(M_all)  # (NUM_GRAPHS, 5)
abs_eigs = np.abs(eigs_M)
trivial_idx = np.argmin(abs_eigs, axis=1)
mask5 = np.ones_like(eigs_M, dtype=bool)
mask5[np.arange(NUM_GRAPHS), trivial_idx] = False
nontrivial_real = np.where(mask5, eigs_M.real, np.inf)
mu_min_real = np.min(nontrivial_real, axis=1)  # (NUM_GRAPHS,)

I5 = np.eye(n)
ones5 = np.ones(n)
EPS_POS = 1e-9

print("beta | #permitted(nonzero) | max asymptotic-margin among permitted | achieved by graph")
overall_best = (-np.inf, None, None)
for beta in np.linspace(2.02, 3.98, 40):
    C = I5[None, :, :] + beta * N_all
    b = np.broadcast_to(ones5[None, :, None], (NUM_GRAPHS, n, 1)).copy()
    x = np.linalg.solve(C, b)[:, :, 0]
    permitted = np.all(x > EPS_POS, axis=1) & nonzero_mask
    npermitted = permitted.sum()
    if npermitted == 0:
        print(f"{beta:.4f} | 0 | -- | --")
        continue
    asym_margin = 1.0 + beta * mu_min_real  # want > 0
    asym_margin_permitted = np.where(permitted, asym_margin, -np.inf)
    best_idx = np.argmax(asym_margin_permitted)
    best_val = asym_margin_permitted[best_idx]
    print(f"{beta:.4f} | {npermitted} | {best_val:.6f} | graph {best_idx}")
    if best_val > overall_best[0]:
        overall_best = (best_val, beta, int(best_idx))

print(f"\nOverall best asymptotic margin among permitted graphs: {overall_best[0]:.8f} "
      f"at beta={overall_best[1]:.4f}, graph={overall_best[2]}")

if overall_best[0] <= 0:
    print("\n=> Among PERMITTED graphs, the asymptotic (large-t) margin NEVER "
          "exceeds 0. This is strong evidence (mechanism identified) that no "
          "n=5 counterexample exists, consistent with the full finite-t "
          "search's -0.01 floor.")
else:
    bi = overall_best[2]
    print(f"\n=> Found a permitted graph with POSITIVE asymptotic margin! "
          f"Inspecting graph {bi}...")
    bits = [(bi >> k) & 1 for k in range(num_bits)]
    Nshow = np.zeros((n, n), dtype=int)
    for bitpos, (a, b) in enumerate(offdiag_pairs):
        Nshow[a, b] = bits[bitpos]
    print(Nshow)
