"""
h=4 case (r=1 isolated/hub vertex, m=5). No free eigenvalue-reduction
factor is available here (dim U = r-1 = 0), so we work with the FULL
degree-5 characteristic polynomial of K directly.

First: L=h=4 (pure permutation pattern on 4 nodes, no fixed points, so it
decomposes into cycles of length >=2 covering all 4 indices -- either one
4-cycle, or two 2-cycles) is ALREADY handled, with no new work, by
Geneson's general exact-eigenvector lemma: for ANY cycle of length l found
in the permutation (single 4-cycle gives l=4; two 2-cycles gives two
l=2 cycles), the vector a supported on that cycle is an EXACT eigenvector
of N (hence of K, for all t), with eigenvalue zeta = exp(2*pi*i*floor(l/2)/l):
  l=2: zeta = exp(pi*i) = -1        (Re = -1)
  l=4: zeta = exp(pi*i) = -1        (Re = -1)
Either way Re(zeta)=-1 <= -1/2, giving K an eigenvalue with real part
1+beta*(-1)=1-beta < 1-2 = -1 < 0 whenever beta>2. So L=h=4 is impossible
for ALL t, exactly, with zero new work -- confirmed below by direct
construction for both cycle-type patterns, as a sanity check.

Remaining task: L in {5,...,12} (h=4's genuinely new cases). Enumerate
isomorphism classes (up to the 24 permutations of 4 labeled nodes), build
the full 5x5 K, extract the quintic characteristic polynomial (NO
reduction available), and test it against the quintic Routh-Hurwitz
criterion (5 Hurwitz-matrix leading principal minors, all must be
positive, after the z->-w sign flip to the standard negative-real-part
convention) for emptiness against the legal region beta>2, t>0,
t(beta-2)>1.
"""
import sympy as sp
import itertools

beta, t = sp.symbols('beta t', positive=True)
n = 5

def build_K(local_pattern, h):
    N = sp.zeros(n, n)
    for (i, j), v in local_pattern.items():
        N[i, j] = v
    return sp.eye(n) + beta * N + t * sp.ones(n, n)

def canonical_form(pattern, h):
    best = None
    for perm in itertools.permutations(range(h)):
        relabeled = tuple(sorted((perm[i], perm[j], v) for (i, j), v in pattern.items()))
        if best is None or relabeled < best:
            best = relabeled
    return best

# ---- sanity check: L=h=4 cases (single 4-cycle, and two 2-cycles) ----
print("=== Sanity check: L=h=4 cases (should already be exactly ruled out) ===")

# single 4-cycle: 0->1->2->3->0 in the NONEDGE pattern
cyc4 = {(0,1):1,(1,2):1,(2,3):1,(3,0):1}
for k in [(i,j) for i in range(4) for j in range(4) if i!=j and (i,j) not in cyc4]:
    cyc4[k] = 0
K4 = build_K(cyc4, 4)
zeta4 = sp.exp(sp.pi*sp.I)  # l=4: floor(4/2)=2, zeta=exp(2*pi*i*2/4)=exp(pi*i)=-1
a4 = sp.Matrix([[1, zeta4**-1, zeta4**-2, zeta4**-3, 0]])
check4 = sp.simplify(a4*K4 - (1+beta*zeta4)*a4)
print("4-cycle: a^T K - (1+beta*zeta)a^T =", check4, " (zeta =", sp.nsimplify(zeta4), ")")

# two 2-cycles: 0<->1 swap, 2<->3 swap (as permutation; in NONEDGE pattern
# this means N[0,1]=N[1,0]=1 (pair 0,1 "exactly one 1 per row" -> row0's
# single 1 is at col1, row1's single 1 is at col0) and similarly N[2,3]=N[3,2]=1
two2 = {(0,1):1,(1,0):1,(2,3):1,(3,2):1}
for k in [(i,j) for i in range(4) for j in range(4) if i!=j and (i,j) not in two2]:
    two2[k] = 0
K4b = build_K(two2, 4)
zeta2 = sp.exp(sp.pi*sp.I)  # l=2: floor(2/2)=1, zeta=exp(2*pi*i*1/2)=exp(pi*i)=-1
a2 = sp.Matrix([[1, zeta2**-1, 0, 0, 0]])  # supported on the {0,1} 2-cycle only
check2 = sp.simplify(a2*K4b - (1+beta*zeta2)*a2)
print("two 2-cycles (using just the {0,1} cycle): a^T K - (1+beta*zeta)a^T =", check2)
print()

# ---- main task: L in {5,...,12}, h=4 ----
print("=== Enumerating h=4 isomorphism classes with L in {5,...,12} ===")
pairs = [(i, j) for i in range(4) for j in range(4) if i != j]
seen_canon = {}
for bits in itertools.product([0, 1], repeat=12):
    L = sum(bits)
    if L < 5:
        continue
    pattern = {pairs[k]: bits[k] for k in range(12)}
    c = canonical_form(pattern, 4)
    if c not in seen_canon:
        seen_canon[c] = pattern

print(f"Number of isomorphism classes with L in 5..12: {len(seen_canon)}")
