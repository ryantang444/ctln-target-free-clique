# A genuine CTLN with a stable non-minimal fixed point

**Status:** small, verified, likely-novel observation connecting two 2025–2026
papers in the combinatorial threshold-linear network (CTLN) literature.
Not a new theorem with a clean proof — a fact established by exact
computation on an existing example. Full verification: `verify.py` (exact
rational arithmetic throughout, no floating point in any load-bearing step).

> **Where this sits (2026-12-07).** This document is Contribution 1 and is
> still current as a standalone record; the same material appears as §6 of
> `writeups/paper2/writeup2.tex`, which is the paper. The project's main result is
> elsewhere: the target-free clique conjecture is now **proved at n=5**
> (`code/n5_h5/RESULTS.md`). Two claims in earlier versions of this file were
> wrong and are fixed below — Geneson's 3-neuron example is a nested
> stable–stable pair, and the CTLN minimality question is *effectively*,
> not *explicitly*, open.

## 1. What this is actually about

Combinatorial threshold-linear networks (CTLNs) are a model of recurrent
cortical dynamics introduced by Carina Curto, Katherine Morrison, and
collaborators. An *n*-neuron CTLN is built from nothing but a directed graph
$G$ on $n$ nodes plus two scalars $\varepsilon,\delta$:

$$
W_{ij} = \begin{cases} 0 & i=j \\ -1+\varepsilon & j \to i \text{ in } G \\ -1-\delta & j \not\to i \text{ in } G\end{cases}
\qquad \dot x = -x + [Wx+\theta\mathbf 1]_+,
$$

with the *legal range* $\theta>0,\ \delta>0,\ 0<\varepsilon<\delta/(1+\delta)$.
Every connection is inhibitory; an edge means *weaker* inhibition, a
non-edge means *stronger* inhibition. A subset of neurons $\sigma$ "supports
a fixed point" if turning on exactly those neurons is self-consistent
(positive activity on $\sigma$, net-negative drive to everyone outside
$\sigma$); the fixed point is *stable* if small perturbations decay back to
it (equivalently, the restricted Jacobian $-I+W_\sigma$ has every eigenvalue
with negative real part).

Two conjectures about this model were both standing as of late 2025:

1. **Target-free clique conjecture** (Curto–Geneson–Morrison 2019/2024): the
   stable fixed-point supports of a CTLN are *exactly* its target-free
   cliques (bidirected cliques with no outside vertex receiving an edge from
   every clique member).
2. **Minimality conjecture** (Curto et al. 2024): every stable fixed point
   of *any* threshold-linear network (TLN) — CTLN or general — has *minimal*
   support, i.e. no proper subset of its active neurons is itself a
   fixed-point support.

Both turned out to be false, in papers by Jesse Geneson:

- Nov 2025, ["Stable non-minimal fixed points of threshold-linear
  networks"](https://arxiv.org/abs/2511.05517): an explicit 3-neuron
  **general competitive TLN** (real-valued inhibitory weights) with a
  nested pair of **stable** fixed points — both the full support {1,2,3}
  and the proper subset {2} are stable. That is strictly stronger than
  "non-minimal", and stronger than what the CTLN example below achieves,
  where the contained fixed point is unstable. (An earlier version of this
  file described his result as merely producing a non-minimal fixed point,
  which understated it.) 3 neurons is proved minimal for this phenomenon (no 2-neuron
  example exists). Section 8 of that paper notes: if the target-free clique
  conjecture (1) were true, it would *imply* minimality for CTLNs
  specifically, because every clique fixed point is automatically minimal
  (Prop. 8.1). But the paper leaves **effectively** open whether an actual
  CTLN — not just a general TLN — can have a stable non-minimal fixed point:
  it is natural and unaddressed there, not posed as a literal question (the
  conclusion ends on a declarative contrast). Conjecture (1) was still
  unresolved for CTLNs when it was written.
- Jul 2026, ["A six-neuron counterexample to the target-free clique
  conjecture"](https://arxiv.org/abs/2607.21396): an explicit 6-neuron CTLN
  whose full support is a stable fixed point but is *not* a clique,
  disproving (1). This paper never checks minimality of that fixed point —
  it wasn't the question being asked.

**The gap:** nobody had checked whether the specific example that killed
conjecture (1) also answers the open question from the other paper.

## 2. What I actually did

I did **not** construct a new graph or a new counterexample from scratch.
I took Geneson's already-published 6-neuron graph (built only to kill the
clique conjecture) and asked a question neither of his papers asks: *is its
known stable fixed point minimal?* I answered this by direct computation —
solving the fixed-point linear systems on every one of the 62 proper
nonempty subsets of the 6-neuron support and checking the fixed-point
conditions exactly. Two of those subsets turned out to also be fixed
points, which by definition means the full-support stable fixed point is
**not minimal**. That's the entire method: reuse + exhaustive exact check,
not a new construction.

### The graph

Recovered from the "nonedge matrix" $N$ in Geneson's Theorem 3.2 (vertices
labeled 1–6):

- Bidirectional pairs: $1\!\leftrightarrow\!2,\ 1\!\leftrightarrow\!3,\
  2\!\leftrightarrow\!3,\ 2\!\leftrightarrow\!5,\ 3\!\leftrightarrow\!4$
- One-directional edges: $1\to5,\ 1\to6,\ 2\to6,\ 3\to6,\ 4\to1,\ 4\to2,\
  5\to3,\ 6\to4,\ 6\to5$

Note $\{1,2,3\}$ is an honest clique — but node 6 receives an edge from all
of 1, 2, 3, so 6 is a *target* of that clique, meaning $\{1,2,3\}$ is **not**
target-free. Under the (false) conjecture (1), a clique with a target
should support no fixed point at all; the whole point of Geneson's
construction is that the full 6-neuron population, including this
"problematic" node 6 plus two more nodes (4, 5) outside the clique, finds a
joint stable equilibrium anyway.

### Parameters

$\varepsilon = 1/100,\ \delta = 29/2500 = \tfrac{29}{25}\varepsilon,\
\theta = 1$ — inside the legal range, and (checked exactly against all 63
nonempty subsets and their column-replacement determinants) fully
nondegenerate.

## 3. The result

At these parameters:

- **Full support $\{1,2,3,4,5,6\}$** is a fixed point with
  $x^\* = \left(\tfrac{2159702500}{20884327249},\ \tfrac{3423437500}{20884327249},\ \tfrac{3423437500}{20884327249},\ \tfrac{4606577500}{20884327249},\ \tfrac{15812500}{564441277},\ \tfrac{6715952500}{20884327249}\right) \approx (0.103,\ 0.164,\ 0.164,\ 0.221,\ 0.028,\ 0.322)$,
  and it is **stable**: the exact characteristic polynomial of the
  restricted Jacobian passes the Routh–Hurwitz test with every first-column
  entry a *positive rational number* (no floating point involved at all).
- **$\{2,3,5,6\}$** is *also* a fixed point: $x^\*=(\tfrac{2500}{9979},\tfrac{2500}{9979},\tfrac{2500}{9979},\tfrac{2500}{9979})$,
  with strictly negative net drive to nodes 1 and 4 ($-29/9979$ each). It is
  unstable.
- **$\{2,3,4,5,6\}$** is *also* a fixed point, with strictly negative net
  drive to node 1 ($-29789/41377528$). Also unstable.
- No other proper nonempty subset (60 others checked) is a fixed point.

Since $\{2,3,5,6\}\subsetneq\{2,3,4,5,6\}\subsetneq\{1,...,6\}$ are both
valid fixed-point supports properly contained in the full support, **the
stable full-support fixed point is not minimal** — by definition, exactly
the phenomenon the minimality conjecture said couldn't happen, now exhibited
in a genuine graph-defined CTLN rather than a general TLN.

This held up, with the *same two witness subsets*, for every
$\varepsilon \in \{1/20,\,1/50,\,1/500,\,1/1000,\,1/20000\}$ tested (at
$\delta = \tfrac{29}{25}\varepsilon$) — not a one-off coincidence at a single
parameter value. Full-support stability only kicks in once $\varepsilon$ is
small enough (between $1/50$ and $1/20$ in this family), consistent with
Geneson's own "for all sufficiently small $\varepsilon$" phrasing.

## 4. Intuition

**Why is a 6-neuron, non-clique set stable at all?** As $\varepsilon,\delta
\to 0$, every entry of $W$ off the diagonal tends to $-1$, regardless of
which edges are present — the graph structure becomes an infinitesimal
perturbation on top of the *fully symmetric* all-to-all-inhibition network.
In that symmetric limit, the all-active, equal-activity state is always a
fixed point, and Geneson's construction (via a perturbative/Rouché's
theorem argument, not reproduced here) shows that for this particular
graph's specific pattern of edges/non-edges, the small asymmetric correction
keeps all six eigenvalues on the stable side rather than pushing one across
zero. This is a delicate, engineered fact about this graph — it is not a
generic phenomenon of competitive networks, which is exactly why it took a
deliberately constructed counterexample (and, per Geneson's acknowledgments,
LLM-assisted proof search) to find one at all.

**Why is it non-minimal?** The general-principle version, echoing Geneson's
own description of his 3-neuron TLN example: *nothing about competitive
(purely inhibitory) dynamics forces a "parsimony" property.* Whether a
subset $\sigma$ can sustain itself as a fixed point is a self-contained
linear-algebra question about $\sigma$ alone; whether a *larger* set $\sigma'
\supset \sigma$ can *also* sustain itself is a completely separate
computation, because adding more active neurons changes the inhibitory
balance felt by everyone. Concretely here: when only $\{2,3,5,6\}$ are
active, the inhibition they jointly send to neurons 1 and 4 is just barely
enough to keep both off (margins of about $-0.003$, i.e. $-29/9979$ — a
small margin, not a robust structural gap). But once 1 and 4 are *also*
allowed to be active, the system redistributes: nodes 1 and 4 aren't simply
"the same network plus two extra neurons," they change the activity levels
of 2, 3, 5, 6 too (compare $x^\*_{\{2,3,5,6\}} = 0.25$ uniformly vs.
$x^\*_{\text{full}}$ ranging from $0.10$ to $0.32$), and the new 6-way
balance happens to leave 1 and 4 just barely net-positive. There is no deep
combinatorial reason this has to happen — it's a knife's-edge numerical
coincidence that Geneson's graph, engineered for an unrelated purpose, also
happens to sit on.

**Honest caveat on novelty:** I read both of Geneson's papers in full and
neither states this connection. I can't rule out that it's folklore known
to the author or unpublished elsewhere, but it isn't in either arXiv paper
as written. This is a small, derivative observation, not a new theorem —
exactly the kind of "low-hanging fruit" this exercise was looking for.

## 5. How to verify this yourself

```
cd ctln_proj
python3 verify.py
```

The script rebuilds the graph from the nonedge matrix, checks legality and
full nondegeneracy, solves all three fixed points exactly, runs an exact
(rational-arithmetic) Routh–Hurwitz stability test on each, exhaustively
scans all 62 proper nonempty subsets of the full support for other fixed
points, and re-checks robustness across six different $\varepsilon$ values.
Every numeric claim above is an assertion in that script.

## 6. Natural next steps (not done here)

1. Check whether $\{2,3,5,6\}$ can be made *stable in its own right* (it
   isn't, at these parameters) — that would upgrade this from "non-minimal"
   to an actual nested *chain* of stable attractors within one CTLN.
2. Search small graphs ($n=3,4,5$) directly for a genuine CTLN with a
   stable non-minimal fixed point — the general-TLN version needed only 3
   neurons, so reusing a 6-neuron graph built for a different purpose is
   likely far from the smallest possible example.

## References

- Curto, Geneson, Morrison, "Stable fixed points of combinatorial
  threshold-linear networks," *Advances in Applied Mathematics* 154 (2024).
  [arXiv:1909.02947](https://arxiv.org/abs/1909.02947)
- Geneson, "Stable non-minimal fixed points of threshold-linear networks,"
  preprint (2025). [arXiv:2511.05517](https://arxiv.org/abs/2511.05517)
- Geneson, "A six-neuron counterexample to the target-free clique
  conjecture," preprint (2026).
  [arXiv:2607.21396](https://arxiv.org/abs/2607.21396)
- Curto, Morrison, "Graph rules for recurrent neural network dynamics,"
  *Notices of the AMS* 70(4) (2023); extended version
  [arXiv:2301.12638](https://arxiv.org/abs/2301.12638)
