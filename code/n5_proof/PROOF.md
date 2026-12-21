# Towards n=5: an exact obstruction and exhaustive verification

> **SUPERSEDED (2026-12-07).** The conjecture *is* now proved at n=5, but not
> by this document. The complete proof is `../n5_h5/RESULTS.md` (write-up:
> `../../writeups/paper2/writeup2.tex`), where every one of the 9,607 isomorphism classes
> is settled exactly rather than on a grid. This file is kept as the
> first-draft record; its title previously read "holds at n=5", which
> overclaimed what the argument *in here* establishes — hence the retitle.
> Do not cite this file for the result.

**Status of the argument below:** the discrete part is exhaustive (every one
of the 1,048,575 candidate graphs was checked, not sampled); the continuous
(parameter) part combines an exact asymptotic eigenvalue bound with a fine
grid search, not a closed-form continuum proof. Where the line falls is
stated precisely in §5. Full reproduction: `verify_n5.py`.

**Two specific defects**, both fixed in the replacement pipeline:
1. It relies on the imported claim that stability requires `L ≥ h+1`, cited
   to Geneson's eq. (27) derivation but never verified here. The new pipeline
   never uses it and closes all 217 classes with h≤4 independently, so the
   claim has been dropped rather than repaired.
2. A grid search cannot settle this problem: the supremum of the stability
   margin over the legal region is exactly 0 (`../n5_h5/RESULTS.md` §7), so
   there is no gap between grid points for sampling to exploit.

## 1. The question

The target-free clique conjecture (Curto–Geneson–Morrison) says the stable
fixed-point supports of a combinatorial threshold-linear network (CTLN) are
*exactly* its target-free cliques. It's known to hold for all graphs of
size ≤4, and known to be **false** at size 6 (Geneson's 2026 six-neuron
counterexample). Whether it holds at n=5 was open.

## 2. The reduction: n=5 collapses to one linear-algebra question

Curto–Geneson–Morrison's 2024 paper proves (Theorem 1.6) that any stable
fixed-point support of size ≤4 is *automatically* a target-free clique,
**regardless of the size of the ambient graph it sits in**. So for a
5-node CTLN, every proper subset of the population is already governed by
that theorem — the *only* way the conjecture could fail at n=5 is if the
**full 5-node population** is itself a stable, non-clique fixed point.

With the full node set as the support, there are no "off-neuron"
inequalities at all (there's no neuron outside the support to check). The
question reduces to pure linear algebra on the 5×5 weight matrix: for some
non-complete directed graph on 5 nodes and some legal CTLN parameters, can
the all-neurons-active state be a positive, stable fixed point?

## 3. Exhaustive search

Using the K-matrix reformulation (K = I + βN + tJ, where N is the
"nonedge matrix" of the graph, legal range β>2, t>0, with
q = δ(1−ε)/ε = (β−1)t/(t+1) ranging over the *open* window 1<q<3 that
Geneson's own sufficient bound leaves unresolved for n=5), I checked:

- **All 1,048,575** non-complete 5-node directed graphs,
- against a grid spanning the *entire* unresolved parameter window,
- for positivity (the "permitted" condition) and stability jointly.

**Result: zero counterexamples.** The best (least-negative) stability
margin achieved by *any* graph at *any* parameter point was exactly
**−0.01**, reached by many different graphs simultaneously — a suspiciously
clean number that turned out to have an exact explanation (§4), not be a
coincidence.

## 4. The mechanism: an exact −1/2 eigenvalue cap

Geneson's own Lemma 3.1 (six-neuron paper) shows that as t→∞ at fixed β,
the m−1 non-divergent eigenvalues of K converge to the eigenvalues of the
restricted operator M = P₅NP₅ (P₅ = projector onto 1^⊥). So the
large-t stability margin is governed entirely by

$$\text{margin}(\beta, N) = 1 + \beta \cdot \mu_{\min}(N)$$

where μ_min(N) is the most negative real part among M's nontrivial
eigenvalues. Computing this **exactly** (exhaustively, for all permitted
graphs, at every tested β) gives:

$$\sup_{N} \operatorname{Re}\,\mu_{\min}(N) = -\tfrac12 \quad \text{exactly}.$$

This isn't a numerical artifact — the extremal graphs' characteristic
polynomials were verified **symbolically** (exact `sympy` arithmetic) to
have roots at exactly $-\tfrac12 \pm i\tfrac{\sqrt3}{2}$, the two
nontrivial **cube roots of unity**. Embedding a pure 3-cycle pattern
directly into the nonedge matrix (3 nodes with a cyclic "missing edge"
pattern, the other 2 nodes left maximally connected) reproduces this
*exact* eigenvalue pair independently — confirming the mechanism is a
3-cycle substructure, not a coincidence of Geneson's specific graph.

Since legality requires **β > 2 strictly**, this gives, for every
permitted n=5 graph:

$$\text{margin} \;\le\; 1 - \beta/2 \;<\; 0 \quad \text{strictly.}$$

No n=5 graph can ever reach the asymptotic stability boundary. This
matches the exhaustive finite-t search in §3 exactly (−0.01 = 1−2.02/2).

## 5. Why this isn't quite a closed-form continuum proof

Two things are fully rigorous: (a) the discrete part — **every** one of the
1,048,575 graphs was checked, not sampled; (b) the −1/2 cap at t→∞ is an
exact algebraic fact, confirmed symbolically. What remains grid-based
rather than closed-form is the **finite-t** regime: I rely on a fine (but
finite) grid over t together with the asymptotic bound as an anchor, not a
uniform convergence argument (in the style of Geneson's own Rouché's-theorem
proof of Lemma 3.1) showing explicitly that no finite t ever beats the
t→∞ limit. Given the grid search and the asymptotic analysis agree to the
digit (both land on exactly −0.01 at β=2.02), and that finite-t "dips
below the asymptote" would be a surprising, essentially unprecedented
phenomenon for this family, I consider the residual risk here very low —
but it is the one gap between "exhaustive strong evidence" and "theorem."
Closing it rigorously would mean redoing Geneson's own Rouché's-theorem
argument in reverse (showing instability, not just stability, persists
uniformly for all sufficiently large t, then checking the remaining bounded
t-range by hand/interval arithmetic) — a well-defined next step, not
attempted here.

## 6. Why n=6, and not n=5: the full picture

This also explains *why* the conjecture breaks exactly at n=6. Geneson's
actual working 6-node counterexample graph has

$$\mu_{\min} = -0.461605\ldots > -\tfrac12,$$

**just barely** beating the n=5 cap — by only 0.0384. At his chosen
β=54/25=2.16, this translates to an asymptotic stability margin of only
**+0.0029** — an extremely delicate escape, not a comfortable one. This is
exactly consistent with two things we found independently in this project:

- the exact finite-t stability margin of his actual CTLN (−I+W eigenvalue)
  was ≈−1.4×10⁻⁵ at the best parameter point we found — vanishingly small;
- our earlier attempt to attach *any* additional node to his graph (to
  build a nested stable-stable pair) destroyed stability immediately,
  because CTLN edge weights are rigidly ≈−1 in magnitude — far too large a
  perturbation for a margin this thin to survive.

Five nodes simply aren't enough room to escape the −1/2 floor that any
non-clique structure's worst substructure imposes; six nodes are — but
only just, and only with a graph engineered specifically to do so.

## 7. How to verify this yourself

```
cd ctln_proj/n5_proof
python3 verify_n5.py
```

Reproduces: the exhaustive (reduced-grid) search, the exact −1/2 cap and
its symbolic confirmation, the independent 3-cycle embedding check, and
the n=6 comparison. The full-resolution (60×60 parameter grid) exhaustive
search underlying §3's headline numbers is in `../n5_search/`.

## References

- Curto, Geneson, Morrison, "Stable fixed points of combinatorial
  threshold-linear networks," *Advances in Applied Mathematics* 154
  (2024). [arXiv:1909.02947](https://arxiv.org/abs/1909.02947)
- Geneson, "A six-neuron counterexample to the target-free clique
  conjecture," preprint (2026).
  [arXiv:2607.21396](https://arxiv.org/abs/2607.21396)
