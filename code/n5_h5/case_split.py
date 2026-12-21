r"""STRUCTURAL CASE SPLIT: what do the survivors actually look like?
================================================================

The hypothesis under test was: "the survivors basically all contain a
rock-paper-scissors triangle of strong inhibition", which would turn the tail
of the funnel into tens of readable cases.

RESULT: as stated it is FALSE, and the script measures by how much.  What is
true is a weaker dichotomy (sec.2) and a clean cycle lemma (sec.3).

-----------------------------------------------------------------------------
SEC 1  the triangle hypothesis, measured

Of the 119 h=5 classes surviving Stage C, 39 have T = 0 -- no directed triangle
of nonedges anywhere.  So "all survivors contain a triangle" is wrong by 33%.

SEC 2  what IS true

By the sharp e3 corollary (closed_forms.py sec.5): for a permitted h=5 graph,
T = 0 and Delta <= 0 together force e3 < 0.  So every permitted h=5 graph that
survives e2 and e3 satisfies

        T > 0   OR   Delta > 0,

i.e. it has a directed triangle of nonedges, or an excess of nonedge 2-paths
over mutual nonedges.  That is the correct form of the hypothesis; the triangle
alone is not enough, and 17 of the 97 surviving h=5 classes have T=0 with
Delta>0.

SEC 3  THE CYCLE LEMMA (readable, and it does give a 4-way split)

Lemma C says every row of N is nonzero for a permitted h=5 graph.  A digraph on
5 vertices in which every vertex has out-degree >= 1 must contain a directed
cycle (follow out-edges; the walk repeats a vertex within 5 steps).  Hence

    LEMMA.  The nonedge digraph of every permitted h=5 graph contains a
    directed cycle of length 2, 3, 4 or 5.

Combined with Lemma B this is suggestive, because a PURE k-cycle of nonedges
contributes left eigenvalues mu = the k-th roots of unity, and
Re mu <= -1/2 -- Lemma B's fatal threshold -- holds for

    k=2: mu=-1            (Re = -1,     fatal)
    k=3: mu=exp(2pi i/3)  (Re = -1/2,   fatal, exactly on the boundary)
    k=4: mu=+-i           (Re = 0,      NOT fatal)
    k=5: Re = -0.809      (fatal)   and Re = +0.309 (not)

so only length 4 is structurally safe.  The survivors are therefore the graphs
whose nonedge cycles exist but whose cycle eigenvectors fail to be ADMISSIBLE
(they must lie in the Krylov complement W = {a : a^T 1 = a^T N 1 = ... = 0}).
Sec.3 measures the girth distribution of the survivors to see whether that
yields a usable split.

SEC 4  the de-enumeration attempt that FAILS, recorded so it is not retried

Every criterion in closed_forms.py depends on the graph only through 12 integer
statistics.  It is therefore tempting to enumerate realisable STATISTIC VECTORS
instead of graphs.  That does not compress: the 154 survivors carry 147
distinct vectors, and the 707 permitted classes carry 641.  The statistics are
very nearly injective on exactly the set where compression was wanted.

Run:  PYTHONPATH=. python3 case_split.py
"""
import os
import sys
import collections
from itertools import permutations

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from closed_forms import stats, code_to_N, SYM

L_, P_, Pi_, T_ = SYM[0], SYM[1], SYM[2], SYM[3]


def np_stats(M, n=5):
    """(L, P, T, sigma, Delta) the cheap way."""
    L = int(M.sum())
    P = int(sum(M[i, j] * M[j, i] for i in range(n) for j in range(n) if i < j))
    M2 = M @ M
    T = int(np.trace(M2 @ M)) // 3
    sig = int(M2.sum())
    return L, P, T, sig, sig - n * P


def girth(M, n=5):
    """Length of the shortest directed cycle, or None."""
    for k in range(2, n + 1):
        for p in permutations(range(n), k):
            if p[0] != min(p):
                continue
            if all(M[p[i], p[(i + 1) % k]] for i in range(k)):
                return k
    return None


if __name__ == '__main__':
    reps = np.load(os.path.join(HERE, 'reps.npy')).astype(np.int64)
    perm = np.load(os.path.join(HERE, 'perm_union.npy'))
    h_arr = np.load(os.path.join(HERE, 'h_arr.npy'))
    rem_h5 = np.load(os.path.join(HERE, 'h5_remaining.npy')).astype(np.int64)
    rem_low = np.load(os.path.join(HERE, 'low_h_remaining.npy')).astype(np.int64)
    rem154 = np.concatenate([rem_low, rem_h5])
    perm_codes = reps[perm]

    print("=" * 74)
    print("SEC 1  the triangle hypothesis on the 154 Stage-C survivors")
    for name, codes in [("all 154", rem154), ("119 h=5", rem_h5),
                        ("35 h<=4", rem_low)]:
        st = [np_stats(code_to_N(int(c))) for c in codes]
        T0 = sum(1 for x in st if x[2] == 0)
        D0 = sum(1 for x in st if x[4] <= 0)
        both = sum(1 for x in st if x[2] == 0 and x[4] <= 0)
        print(f"   {name:9s}: T=0 on {T0:3d}/{len(codes):3d}, "
              f"Delta<=0 on {D0:3d}, T=0 AND Delta<=0 on {both:3d}")
    print("   ==> 'all survivors contain a triangle' is FALSE (39 of 119 h=5")
    print("       survivors have no directed nonedge triangle at all).")

    print("\n" + "=" * 74)
    print("SEC 2  the correct dichotomy, after the sharp e3 corollary")
    # the sharp e3 criterion, n=5
    def e3_kills(M):
        L, P, T, sig, D = np_stats(M)
        return (T == 0 and D <= 0 and 30 - 6*L + 4*D <= 0
                and 10 - 3*L - 12*P + 4*D <= 0 and D - 12*P <= 0
                and -3*L + 4*D <= 0)
    killed = [int(c) for c in rem154 if e3_kills(code_to_N(int(c)))]
    left = [int(c) for c in rem154 if not e3_kills(code_to_N(int(c)))]
    print(f"   sharp e3 kills {len(killed)} of the 154  -> {len(left)} left")
    h5left = [c for c in left if h_arr[c] == 5]
    viol = [c for c in h5left
            if np_stats(code_to_N(c))[2] == 0 and np_stats(code_to_N(c))[4] <= 0]
    t0d = [c for c in h5left if np_stats(code_to_N(c))[2] == 0]
    print(f"   of the {len(h5left)} h=5 classes left: T>0 or Delta>0 holds for "
          f"{len(h5left)-len(viol)}/{len(h5left)}  (violations {len(viol)})")
    print(f"   of those, {len(t0d)} have T=0 but Delta>0 -- the cases the")
    print(f"   triangle hypothesis misses")
    assert not viol, viol

    print("\n" + "=" * 74)
    print("SEC 3  the cycle lemma, and the girth of the survivors")
    bad = [int(c) for c in perm_codes
           if h_arr[c] == 5 and girth(code_to_N(int(c))) is None]
    print(f"   permitted h=5 classes whose nonedge digraph is acyclic: "
          f"{len(bad)}  (lemma predicts 0)")
    assert not bad
    for name, codes in [("707 permitted", perm_codes), ("154 survivors", rem154),
                        (f"{len(left)} after sharp e3", np.array(left))]:
        g = collections.Counter(girth(code_to_N(int(c))) for c in codes)
        print(f"   {name:22s} girth: {dict(sorted(g.items(), key=lambda kv: (kv[0] is None, kv[0])))}")
    print("   Lemma B's fatal threshold Re mu <= -1/2 is met by pure cycles of")
    print("   length 2, 3 and 5 but NOT 4 -- so girth alone does not split the")
    print("   survivors; admissibility of the cycle eigenvector is what decides,")
    print("   and that is per-class exact linear algebra (lemmaB_krylov.py).")

    print("\n" + "=" * 74)
    print("SEC 4  statistic vectors do NOT compress (negative result)")
    for name, codes in [("707 permitted", perm_codes), ("154 survivors", rem154)]:
        vecs = {tuple(int(stats(code_to_N(int(c)))[k]) for k in SYM) for c in codes}
        print(f"   {name:16s}: {len(codes):4d} classes -> {len(vecs):4d} "
              f"distinct statistic vectors")
    vmap = collections.defaultdict(list)
    for c in rem154:
        vmap[tuple(int(stats(code_to_N(int(c)))[k]) for k in SYM)].append(int(c))
    print(f"   multiplicity distribution on the 154: "
          f"{dict(sorted(collections.Counter(len(v) for v in vmap.values()).items()))}")
    print("   ==> enumerating statistic vectors is no cheaper than enumerating")
    print("       graphs.  This route to de-enumeration is closed.")

    print("\nALL CHECKS PASSED")
