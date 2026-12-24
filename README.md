# The target-free clique conjecture at n=5

Combinatorial threshold-linear networks (CTLNs) are graph-parameterized
recurrent network models used in mathematical neuroscience. The **target-free
clique conjecture** (Curto–Geneson–Morrison) says the stable fixed points of a
CTLN are exactly its target-free cliques. It was known to hold for n ≤ 4 and
was disproved at n = 6 by Geneson's six-neuron counterexample, leaving **n = 5
as the one open case.**

**This repository closes n = 5.** The conjecture holds there, so n = 6 is
exactly the size at which it first fails.

## Start here

**[`STATUS.md`](STATUS.md)** — the entry point. It has a banner at the top
pointing at everything current, and the folder contains several superseded
generations of the same work, so read it before opening anything else.

The repository has three top-level folders:

| folder | what is in it |
|---|---|
| [`writeups/`](writeups/) | the papers — both generations |
| [`code/`](code/) | every computation, one folder per stage of the work |
| [`lean/`](lean/) | the Lean 4 + Mathlib verification of the identities and sign lemmas |

| what | where |
|---|---|
| the paper (31 pp.) | [`writeups/paper2/writeup2.pdf`](writeups/paper2/writeup2.pdf) |
| the arXiv manuscript (30 pp., no coda) | [`writeups/arxiv/`](writeups/arxiv/) |
| the proof, in full | [`code/n5_h5/RESULTS.md`](code/n5_h5/RESULTS.md) |
| the audited elimination table | [`code/n5_h5/FUNNEL.txt`](code/n5_h5/FUNNEL.txt) |
| three attempts at removing the enumeration | [`code/n5_h5/DEENUM.md`](code/n5_h5/DEENUM.md) |
| machine-checked lemmas (no `sorry`) | [`lean/README.md`](lean/README.md) |
| a stable non-minimal CTLN fixed point | [`WRITEUP.md`](WRITEUP.md), `code/verify.py` |
| superseded, banners explain why | `writeups/paper/`, `code/n5_proof/`, `code/n5_proof_exact/`, `code/n5_search/` |

## What the result actually is

An honest one-line description: *a computer-assisted proof, exhaustive over
all 9,607 isomorphism classes of nonedge matrix (1,048,575 matrices), in which
every step is exact because three structural obstructions remove the (β,t)
parameter continuum.* It is **not** a proof you read end-to-end by hand —
machine casework begins at 2,072 classes. See `RESULTS.md` §5b before
describing its strength to anyone.

The part most likely to be reusable is not n = 5 but the three obstructions,
each stated for **arbitrary** network size and independent of the continuous
parameters: a feasibility obstruction (a zero row of the nonedge matrix forces
a universal hub), a density obstruction (`L ≥ C(n,2)`, sharpened to
`C(n,2)/2` via `e3`), and a spectral obstruction (any left eigenvector of the
nonedge matrix summing to zero gives an exact, parameter-free eigenvalue).

## Reproducing

Needs Python with `numpy`, `sympy`, `mpmath`. No solver, no SDP, no network.

```sh
cd code/n5_h5
PYTHONPATH=. python3 census.py          # the 9,607-class census
PYTHONPATH=. python3 cad_exact.py --selftest
PYTHONPATH=. python3 cad_exact.py       # the exact quadrant decision procedure
PYTHONPATH=. python3 density_e3.py      # the e3 density bound, general n
PYTHONPATH=. python3 validate_cad.py    # soundness + cross-check vs certs.py
```

Each stage of the funnel is an independent script with its own `.log`, and an
audit confirms the stages partition all 9,607 classes with none unaccounted
for and none counted twice. Large derived arrays (~50 MB) are gitignored;
`.gitignore` names the script that regenerates each.

## Two traps, if you work on this family

Both produced confident wrong answers rather than visible errors:

1. **Never** evaluate eigenvalues of `K = I + βN + tJ` in floating point at
   large `t`. The informative part is O(1) while `tJ` is O(t), so past t ≈ 1e15
   the signal is below double precision — this once reported a margin of
   exactly +1.0 for *every* graph, a fake counterexample everywhere.
2. **Never** screen permittedness with an absolute tolerance. The entries of
   `x = (I+βN)⁻¹1` decay like β⁻ᵏ, so a `1e-9` cutoff silently discards 110 of
   the 707 permitted classes at β = 2e4 — a coverage gap disguised as a filter.

## Status

Unpublished and unrefereed. One external input carries the reduction and is
not re-proved here: Curto–Geneson–Morrison's Theorem 1.6, that any stable
fixed point of size ≤ 4 is a target-free clique regardless of ambient graph
size. That is what reduces n = 5 to the full-support case, so it is the single
load-bearing citation ([arXiv:1909.02947](https://arxiv.org/abs/1909.02947),
v3; journal version *Adv. Appl. Math.* **154** (2024), 102652).

Its **statement** has been checked against arXiv v3 — it is Theorem 1.6 there,
it reads as quoted in the paper, and it quantifies over supports of size ≤ 4
inside an ambient graph of *arbitrary* size, which is the reading the
reduction needs. (The abstract's phrase "graphs of size n ≤ 4" invites the
weaker reading; the theorem is the stronger one. That source also states the
consequence we use: counterexamples can occur only in subgraphs of size ≥ 5.)
Its **proof** has not been independently checked — that is the top open item.

`writeups/paper2/writeup2.tex` §10.6 states precisely which claims are closed-form
theorems, which are per-class exact computations, and which are
machine-generated certificates.
