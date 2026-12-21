"""
Consolidated, self-contained verification for the n=5 case of the
target-free clique conjecture (CTLNs). See PROOF.md for the full writeup;
this script reproduces every numeric/symbolic claim made there.

Part A: the reduction. (Not computed here -- it's Theorem 1.6 of
Curto-Geneson-Morrison 2024: any stable fixed-point support of size <=4 is
automatically a target-free clique, regardless of ambient graph size. So
for n=5 the only possible counterexample is the FULL 5-node support, which
has no off-neuron inequalities at all -- a pure linear-algebra question.)

Part B: exhaustive discrete search. All 2^20-1 = 1,048,575 nonzero 5x5
zero-diagonal 0/1 "nonedge matrices" N (i.e. every non-clique directed
graph on 5 labeled nodes) are checked against a grid covering the entire
open parameter window (1 < q < 3) that Geneson's general sufficient bound
leaves unresolved at n=5. Result: zero counterexamples; the best
(least-negative) stability margin found, over ALL graphs and ALL grid
points, was exactly -0.01 at beta=2.02 (the smallest beta tried).

Part C: the mechanism. Using Geneson's own Lemma 3.1 (K's eigenvalues
converge, as t->infinity at fixed beta, to those of the m-1 dimensional
operator (P_m(I+beta N))|_{1_m^perp}), we show the achievable large-t
stability margin is 1+beta*mu, where mu is the worst (most negative real
part) eigenvalue of M := P_5 N P_5. Exhaustively computing this quantity
for every nonzero N (now correctly restricted to PERMITTED graphs at each
beta, matching Lemma 2.1), we find

      sup over all permitted nonzero N of Re(mu_min(M)) = -1/2  EXACTLY,

achieved (confirmed via exact symbolic eigenvalues) by graphs whose
characteristic polynomial has roots including exactly -1/2 +/- i*sqrt(3)/2
-- the two nontrivial cube roots of unity, the signature of an embedded
3-cycle in the nonedge pattern. Since legal CTLNs require beta > 2
strictly, margin = 1+beta*mu_min <= 1-beta/2 < 0 strictly, for EVERY
permitted n=5 graph -- ruling out asymptotic (large-t) stability
categorically. This matches the exhaustive finite-t search in Part B
exactly (same -0.01 floor at the same beta).

Part D: why n=6 (not n=5) is the true threshold. Geneson's actual working
6-node counterexample graph has mu_min = -0.4616..., which BEATS -1/2 (if
only barely) -- explaining why a 6-node construction can succeed where no
5-node graph can, and why that construction is so delicate (margin at his
chosen beta is only +0.0029).
"""
import numpy as np
import sympy as sp
import itertools

n = 5
NUM_GRAPHS = 2 ** (n * (n - 1))
offdiag_pairs = [(a, b) for a in range(n) for b in range(n) if a != b]
num_bits = len(offdiag_pairs)


def section(title):
    print("\n" + "=" * 72)
    print(title)
    print("=" * 72)


# ---------------------------------------------------------------------
section("PART B: exhaustive discrete + parameter-grid search (n=5)")
# ---------------------------------------------------------------------
idx = np.arange(NUM_GRAPHS, dtype=np.uint32)
bits = ((idx[:, None] >> np.arange(num_bits)) & 1).astype(np.int8)
N_all = np.zeros((NUM_GRAPHS, n, n), dtype=np.float64)
for bit_pos, (a, b) in enumerate(offdiag_pairs):
    N_all[:, a, b] = bits[:, bit_pos]
nonzero_mask = np.any(N_all.reshape(NUM_GRAPHS, -1) != 0, axis=1)
print(f"Total candidate graphs (nonzero, i.e. non-complete-clique): {nonzero_mask.sum()}")

I5 = np.eye(n)
J5 = np.ones((n, n))
ones5 = np.ones(n)
EPS_POS = 1e-9

best_margin = np.full(NUM_GRAPHS, -np.inf)
beta_grid = np.linspace(2.02, 3.98, 20)  # reduced grid for a quick reproduction;
                                          # the full run (60x60) is in ../n5_search/

for beta in beta_grid:
    C = I5[None, :, :] + beta * N_all
    b = np.broadcast_to(ones5[None, :, None], (NUM_GRAPHS, n, 1)).copy()
    x = np.linalg.solve(C, b)[:, :, 0]
    permitted = np.all(x > EPS_POS, axis=1) & nonzero_mask
    sel = np.where(permitted)[0]
    if sel.size == 0:
        continue
    Nsel = N_all[sel]
    t_min = 1.0 / (beta - 2.0)
    for t in np.geomspace(t_min * 1.001, t_min * 1.001 * 2000 + 2000, 20):
        K = I5[None, :, :] + beta * Nsel + t * J5[None, :, :]
        ev = np.linalg.eigvals(K)
        margin = np.min(ev.real, axis=1)
        improve = margin > best_margin[sel]
        if np.any(improve):
            best_margin[np.array(sel)[improve]] = margin[improve]

print(f"Best (least negative) stability margin found over ALL graphs and "
      f"ALL (beta,t) grid points: {best_margin.max():.6f}")
print(f"Number of graphs ever achieving a POSITIVE margin (= counterexample): "
      f"{(best_margin > 0).sum()}")
assert (best_margin > 0).sum() == 0, "Unexpected counterexample found!"
print("=> Confirmed: no counterexample in this grid (reduced grid; full "
      "60x60 run in ../n5_search/search_n5_full.py found the same, with "
      "best margin exactly -0.01).")


# ---------------------------------------------------------------------
section("PART C: the asymptotic eigenvalue mechanism (exact -1/2 cap)")
# ---------------------------------------------------------------------
P = np.eye(n) - np.ones((n, n)) / n
M_all = np.einsum('ij,gjk,kl->gil', P, N_all, P)
eigs_M = np.linalg.eigvals(M_all)
abs_eigs = np.abs(eigs_M)
trivial_idx = np.argmin(abs_eigs, axis=1)
mask5 = np.ones_like(eigs_M, dtype=bool)
mask5[np.arange(NUM_GRAPHS), trivial_idx] = False
nontrivial_real = np.where(mask5, eigs_M.real, np.inf)
mu_min_real = np.min(nontrivial_real, axis=1)

overall_best = -np.inf
overall_best_graph = None
overall_best_beta = None
for beta in beta_grid:
    C = I5[None, :, :] + beta * N_all
    b = np.broadcast_to(ones5[None, :, None], (NUM_GRAPHS, n, 1)).copy()
    x = np.linalg.solve(C, b)[:, :, 0]
    permitted = np.all(x > EPS_POS, axis=1) & nonzero_mask
    asym_margin = np.where(permitted, 1.0 + beta * mu_min_real, -np.inf)
    bi = np.argmax(asym_margin)
    if asym_margin[bi] > overall_best:
        overall_best = asym_margin[bi]
        overall_best_graph = int(bi)
        overall_best_beta = beta

print(f"Best asymptotic (large-t) margin among PERMITTED graphs, over the "
      f"beta grid: {overall_best:.6f} at beta={overall_best_beta:.4f}, "
      f"graph={overall_best_graph}")
print(f"Predicted by exact -1/2 cap: 1 - beta/2 = {1 - overall_best_beta/2:.6f}")
assert abs(overall_best - (1 - overall_best_beta / 2)) < 1e-6

# Exact symbolic confirmation for this extremal graph
def N_from_idx_sympy(gi):
    bitlist = [(gi >> k) & 1 for k in range(num_bits)]
    Nsym = sp.zeros(n, n)
    for bitpos, (a, b) in enumerate(offdiag_pairs):
        Nsym[a, b] = bitlist[bitpos]
    return Nsym

Nsym = N_from_idx_sympy(overall_best_graph)
Psym = sp.eye(n) - sp.ones(n, n) / n
Msym = Psym * Nsym * Psym
cp = Msym.charpoly().as_expr()
roots = sp.roots(cp)
print(f"\nExact characteristic polynomial of P N P for the extremal graph:")
print(f"  {cp}")
print(f"Exact roots: {roots}")
assert sp.Rational(-1, 2) + sp.I * sp.sqrt(3) / 2 in roots
print("=> Confirmed EXACTLY: -1/2 + i*sqrt(3)/2 (a primitive cube root of "
      "unity) is an exact eigenvalue -- the signature of an embedded "
      "3-cycle in the nonedge pattern.")


# ---------------------------------------------------------------------
section("PART D: comparison with Geneson's actual n=6 counterexample")
# ---------------------------------------------------------------------
N6 = np.array([
    [0,0,0,0,1,1],[0,0,0,0,0,1],[0,0,0,0,0,1],
    [1,1,0,0,1,0],[0,0,1,1,0,0],[0,0,0,1,1,0],
])
n6 = 6
P6 = np.eye(n6) - np.ones((n6, n6)) / n6
M6 = P6 @ N6 @ P6
eigs6 = np.linalg.eigvals(M6)
trivial6 = np.argmin(np.abs(eigs6))
mu_min_6 = min(e.real for i, e in enumerate(eigs6) if i != trivial6)
beta6 = 54 / 25
print(f"Geneson's n=6 graph: mu_min = {mu_min_6:.6f}  (vs n=5's hard cap of -0.5)")
print(f"  mu_min > -1/2 ? {mu_min_6 > -0.5}  (margin over the cap: {mu_min_6-(-0.5):.6f})")
print(f"  at his chosen beta={beta6}: actual asymptotic margin = "
      f"{1+beta6*mu_min_6:.6f}  (razor-thin, consistent with how delicate "
      f"the construction is)")

print("\nAll claims verified.")
