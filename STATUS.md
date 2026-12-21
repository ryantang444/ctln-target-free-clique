# CTLN project — full status (read this first in a fresh session)

> ## UPDATE 2026-12-05: n=5 IS CLOSED. READ `code/n5_h5/RESULTS.md` FIRST.
>
> h=5 (the case this file calls "NOT ATTEMPTED … genuinely unknown whether it
> closes at all") is done, and so is all of n=5. Every one of the 1,048,575
> nonzero N is eliminated exactly: 9,605 of the 9,607 isomorphism classes by a
> finite hand-checkable certificate, the remaining 2 by an exact degenerate-D4
> argument. No counterexample exists at n=5.
>
> The reframing that did it: **permittedness, not stability, kills 93% of h=5**
> (only 707 of 9,607 classes are ever permitted at any β>2 — Lemma A makes this
> t-free and exactly decidable). On top of that: a three-line theorem that
> `L ≥ 10 ⟹ e2 < 0` (58.8% of all graphs in one inequality); Lemma C (a zero row
> of N forces a hub vertex, hence `L ≥ 5` when h=5); and Lemma B, which is the
> old "3-cycle eigenvector trick" stated correctly — *any* left eigenvector of N
> summing to zero gives an exact t-free eigenvalue `1+βμ` of K, so `Re μ ≤ −1/2`
> kills the graph at every legal (β,t). That alone closes 38.8% of h=5.
>
> **Four things below are now known to be wrong or unsafe — see `RESULTS.md` §8:**
> 1. "h≤4 is closed" had a real gap: h=4 has **202** classes, not the 171+cycles
>    enumerated in `h4_combined.py` (h=3 has **13**, not 6+1). The ~37 missing
>    classes rested only on the imported, never-verified claim "stability
>    requires L ≥ h+1". The new pipeline never uses that claim and closes all
>    217 h≤4 classes independently, so the claim should be dropped from the paper.
> 2. The 28 h=4 classes that had only dense-numeric closure now have exact
>    certificates.
> 3. **Floating-point eigenvalues of `K = I + βN + tJ` are garbage for large t.**
>    At t ~ 1e15 the O(1) part falls below double precision against `tJ`; a scan
>    doing this reported a margin of exactly **+1.0 for every class, h=2
>    included** — a fake counterexample everywhere. (`search_n5_largebeta.py`
>    has since been re-checked and is *not* affected — its t never exceeds 6 —
>    but it has a different defect; see the 2026-12-07 update above.)
> 4. The `1 − β/2` cap is attained at **h=5 too** (class 109731, L=9), not only
>    by the h=3 three-cycle; and the supremum of the margin over the legal region
>    is exactly **0**, approached as β→2⁺ and never attained. There is no uniform
>    gap, which is why no perturbative argument can work.
>
>  The restructured paper is `writeups/paper2/writeup2.tex` (30 pp., compiles clean);
> `writeups/paper2/README.md` lists exactly what changed and which claims were fixed.
> The old `writeups/paper/` now carries a superseded banner.
>
> ## UPDATE 2026-12-07: the follow-up items in `RESULTS.md` §10 are done.
>
> * **The SOS/SDP gap is closed without an SDP.** The two degenerate classes
>   are decided by an exact sign-invariant decomposition of the quadrant
>   (`code/n5_h5/cad_exact.py`, RESULTS §6b); the witness is three Sturm root counts
>   at three small rationals. **Do not install a solver for this** — the
>   method is strictly more general than SOS.
> * **The density bound now goes to e3** (`code/n5_h5/density_e3.py`, RESULTS §3b):
>   `L ≥ C(n,2)/2` at every n when the nonedge digraph has no directed
>   triangle and σ ≤ nP — half the e2 threshold. Geneson's n=6 example escapes
>   *precisely* by violating those side conditions (T=4), which says the
>   nonedge triangle count is the thing to chase next, not density.
> * **`search_n5_largebeta.py` is clean of the large-t bug but has another
>   one** (`code/n5_h5/recheck_largebeta.py`, RESULTS §8.6): its t never exceeds
>   5.994, so item 3 below is a false alarm for *that* script — but its
>   absolute `EPS_POS = 1e-9` permittedness cutoff silently drops 110 of the
>   707 ever-permitted classes at β=20000 (all 110 confirmed permitted by
>   exact arithmetic). It must not be quoted as having closed the β>4 gap.
> * **The stale documents are corrected**: `writeups/paper/writeup.tex` and
>   `code/n5_proof/PROOF.md` carry superseded banners, `PROOF.md` is retitled, and
>   `WRITEUP.md` now states Geneson's 3-neuron result correctly (a nested
>   stable–stable pair). The `L ≥ h+1` claim is dropped in all of them.
>   **Note item 1 below is therefore now historical**, and so is the "fix
>   these" framing of the "Known issues" section further down.
>
> Everything in the rest of this file predates that and is kept for context.

This is the master index for an ongoing exploration of combinatorial
threshold-linear networks (CTLNs), a model class in mathematical
neuroscience. Written so a fresh session (no memory of the chat that
produced this) can pick up exactly where this left off. **Read this whole
file before touching anything** — several scripts below contain a bug that
was found and fixed partway through; don't repeat it.

## The research arc, in order

1. Read the CTLN literature (Curto–Geneson–Morrison 2024, Geneson 2025,
   Geneson 2026) to find a small, real, attackable open question.
2. **Contribution 1**: found that Geneson's own published 6-neuron
   counterexample graph (built to disprove a *different* conjecture) also
   has a non-minimal stable fixed point — resolving a question the
   minimality-conjecture paper leaves effectively (not explicitly) open.
3. **Negative result**: tried to extend that into a genuine CTLN with two
   *nested stable* fixed points (stronger than non-minimal). Failed —
   and the failure is now fully explained quantitatively (see below).
4. **Contribution 2 (the big one) — DONE as of 2026-12-05.** The
   "target-free clique conjecture" is known true for n≤4, known false at
   n=6, and n=5 was the one open case. **All of n=5 is now closed**, h=5
   included. Full record in `code/n5_h5/RESULTS.md`; the stale original text of
   this item (which said h=5 was "not yet attempted") has been removed.
   Honest one-line description of the proof: *a computer-assisted proof,
   exhaustive over 9,607 isomorphism classes, in which every step is exact
   because three structural lemmas remove the (β,t) parameter continuum.*
   It is NOT a proof you read end-to-end by hand — see the anatomy table in
   `writeups/paper2/README.md` before describing it to anyone.
5. Wrote a full LaTeX paper. **`writeups/paper/writeup.tex` is SUPERSEDED** — it
   still claims n=5 only as "strong evidence" with a flagged finite-t gap,
   and still carries the fact-check inaccuracies listed below. The current
   paper is **`writeups/paper2/writeup2.tex`** (26 pp., compiles clean with three
   `pdflatex` passes), which fixes all of them and restructures the whole
   thing around the three general lemmas. `writeups/paper2/README.md` is the diff.

## Where everything lives

```
ctln_proj/
├── STATUS.md                  <- this file
├── verify.py, WRITEUP.md      <- Contribution 1 (non-minimal CTLN fixed point)
├── proof/intuition.md         <- plain-language writeup of Contribution 1
├── nested_stable_construction/ <- the FAILED nested-stable-pair attempt
│   ├── search_nested.py        (sink-attachment attempt: 0/64 patterns worked)
│   ├── margin_landscape.py     (found best achievable margin ~-0.00228 for
│   │                            Geneson's graph across the WHOLE param plane)
│   └── debug_nested.py
├── n5_search/                  <- original EXHAUSTIVE grid search over n=5
│   ├── search_n5.py             (phase 1 prototype)
│   ├── search_n5_full.py        (the real one: all 1,048,575 graphs, 60x60
│   │                             grid, found floor = exactly -0.01 at beta=2.02)
│   ├── search_n5_largebeta.py   (closed a reviewer-found coverage gap: beta
│   │                             up to 20000, confirmed margin = 1-beta/2
│   │                             EXACTLY everywhere, not just near beta=2)
│   ├── asymptotic_analysis.py   (BUGGY first attempt -- forgot permitted-ness
│   │                             filter, found a spurious "-0.2" candidate)
│   ├── asymptotic_analysis2.py  (CORRECTED: proved sup Re(mu_min)=-1/2 EXACTLY
│   │                             over all permitted graphs)
│   └── best_margin.npy, best_params.npy, mu_min_real.npy  (saved arrays)
├── n5_proof/                   <- first-draft writeup of the computational result
│   ├── PROOF.md                 (TITLE OVERCLAIMS "holds at n=5" -- needs fixing,
│   │                             see below. Content itself is mostly fine.)
│   └── verify_n5.py
├── n5_proof_exact/              <- THE REAL CLOSED-FORM PROOF WORK (most recent,
│   │                             most important, least written up as prose)
│   ├── h2_and_cycle.py          <- h=2 impossible (2-line counting argument);
│   │                             L=h "pure cycle" case exact for ALL t via
│   │                             Geneson's own eigenvector trick (verified
│   │                             symbolically, zeta=-1/2+i*sqrt(3)/2 for l=3)
│   ├── h3_combined.py           <- h=3, L in {4,5,6}: only 6 isomorphism
│   │                             classes. 4 of 6 close with CLEAN FACTORED
│   │                             certificates (e.g. H3 =
│   │                             -2(beta-1)(2beta+5t+2)(beta^2+beta*t-10t-4)^2
│   │                             -- manifestly <=0, a perfect square times
│   │                             positive stuff). 2 of 6 (one L=4, one L=5
│   │                             pattern) don't factor cleanly; confirmed via
│   │                             dense 400x400 numeric grid instead.
│   ├── h3_full.py, h3_analyze.py <- earlier/buggy versions, superseded by
│   │                             h3_combined.py (see "bug" note below)
│   ├── h4_full.py               <- sanity-checks that L=h=4 (single 4-cycle,
│   │                             or two 2-cycles) is ALSO exactly ruled out
│   │                             by the same eigenvector trick, zero new work
│   ├── h4_combined.py           <- enumerates 171 isomorphism classes for
│   │                             h=4, L in {5,...,12}; closes 81/171
│   │                             immediately via a single always-negative
│   │                             coefficient (numeric, dense sampling)
│   ├── h4_minors.py             <- takes the remaining 90, checks Hurwitz
│   │                             minors Delta2/Delta3/Delta4; closes 62
│   │                             more (143/171 total)
│   ├── h4_joint_check.py        <- checks the last 28 for JOINT Hurwitz
│   │                             feasibility -- WARNING: this script has a
│   │                             REAL BUG, see below
│   ├── h4_final_check.py        <- CORRECTED version of the above (properly
│   │                             requires permitted-ness AND stability
│   │                             together); confirms all 28 safe, best
│   │                             margin found = -1.41 (nowhere near 0)
│   └── *.pkl                    <- intermediate data (sympy srepr strings;
│                                   see "pickle/sympify gotcha" below)
└── paper/
    ├── writeup.tex, writeup.pdf <- the full paper. COMPILES CLEAN but has
                                    known inaccuracies, see below.
```

## The n=5 proof: exactly what's closed and what isn't

The reduction (always true, cheap): by Curto–Geneson–Morrison's Theorem
1.6, any stable fixed point of size ≤4 is automatically a target-free
clique, *regardless of ambient graph size*. So for n=5, the only possible
counterexample is the FULL 5-node support. With full support there are no
off-neuron inequalities — it's pure linear algebra on a 5×5 matrix,
parameterized as K = I + βN + tJ (β>2, t>0, t(β-2)>1 legal), where N is
the graph's "nonedge matrix."

Classify every nonzero N by **h** = number of "nonisolated" indices
(indices with a nonzero row or column in N) and **r = 5-h** = number of
"isolated" indices (indices whose row AND column in N are entirely
zero — these turn out to be nodes bidirectionally connected to
*everyone*, i.e. hub vertices, not disconnected ones).

| h | r | Status |
|---|---|---|
| 2 | 3 | **Closed, 2-line proof.** Stability needs L≥h+1=3 (L = total 1-entries in N), but 2 nonisolated indices can have at most L=2. Contradiction, for any ambient size. |
| 3 | 2 | **Closed.** L=h=3 (pure 3-cycle): exact eigenvector argument, all t, zero computation. L∈{4,5,6}: 6 isomorphism classes, 4 close with clean factored Hurwitz certificates, 2 close via dense numeric verification only. |
| 4 | 1 | **Closed.** L=h=4 (single 4-cycle or two 2-cycles): same exact eigenvector trick, zero new work. L∈{5,...,12}: 171 isomorphism classes, all closed (143 via a single always-negative quantity, 28 via dense joint permitted+stable numeric check). None closed via a hand-checkable factored certificate the way several h=3 cases were — this is numerical, just very thorough (individualized dense sampling per class, not a shared coarse grid). |
| 5 | 0 | **CLOSED 2026-12-05 — see `code/n5_h5/RESULTS.md`.** (Original note below, now obsolete.) This is the hard case: no free eigenvalue to factor out (dim of the trivial eigenspace is r-1 = -1, meaningless — there is no hub vertex at all), full degree-5 characteristic polynomial, and — importantly — this is exactly the regime where Geneson's real n=6 counterexample lives structurally (no hub vertices there either). Likely needs real cleverness, not just more casework; genuinely unknown how long this takes or whether it closes at all this way. |

**The honest overall claim right now**: the conjecture holding at n=5 is
proven in closed form for every graph with at least one hub vertex
(h≤4), and remains computational-only (the original exhaustive search,
`code/n5_search/search_n5_full.py` + `search_n5_largebeta.py`) for h=5. The
h=5 computational result is itself solid (exhaustive over all graphs,
cross-checked by an independent large-β sweep that closed a real
coverage gap a reviewer found) — it's the *proof* that's incomplete
there, not the *evidence*.

## The deeper intuition this work has produced (worth preserving)

- **Why n=6 and not n=5**: every n=5 graph's best possible asymptotic
  stability margin is capped at exactly `1 - β/2` (an exact eigenvalue
  identity for the worst, cyclic-structured graphs). Geneson's actual
  working n=6 graph has μ_min = -0.461605, beating the -1/2 cap by only
  0.0384 — a wafer-thin, deliberately-engineered escape, not a generic
  one. This is why the failed nested-construction attempt
  (`nested_stable_construction/`) failed so badly: that escape margin
  (~0.003 in actual terms) can't survive attaching anything.
- **The L=h cyclic mechanism is general, not n=5-specific**: for ANY
  ambient graph size, a pure cycle of length l in the nonedge pattern
  gives K an EXACT eigenvalue 1+βζ (all t, not asymptotic), with
  Re(ζ) ≤ -1/2, tightest at l=3. This explains a large chunk of *why*
  non-clique structures generically fail, across all h.
- **The r≥1 (hub-vertex) cases all fail, but not for one single reason**:
  some via the clean cyclic mechanism, some via other clean factored
  certificates (like h=3's sum-of-squares H3), and a good number via no
  discovered clean certificate at all (just overwhelming dense numeric
  margin). This mirrors Geneson's own experience: there's no one easy
  theorem, finding an actual stable example took real engineering, and
  h=5 (no hub at all) is exactly where that engineering lives.

## Known issues — ALL FIXED (2026-12-07), in `writeups/paper2/` *and* in the old files

Items 1–3 were fixed in `writeups/paper2/writeup2.tex` on 2026-12-05 and have now been
applied to the superseded files as well: `writeups/paper/writeup.tex` and
`code/n5_proof/PROOF.md` carry banners and the specific claim fixes, `PROOF.md` is
retitled, and `WRITEUP.md`'s understatement of Geneson's 3-neuron result is
corrected. Item 4 was already fixed in code. **Nothing below is outstanding**;
the list is kept as the record of what was wrong and where.

1. **`code/n5_proof/PROOF.md` and `writeups/paper/writeup.tex` Section 9's title**
   overclaim: say "Holds at n=5" when the honest status is "strong
   evidence plus an exact asymptotic obstruction, closed-form for h≤4,
   computational for h=5." Fix the section title and the standalone
   PROOF.md title to something like "Towards n=5: an exact obstruction
   and exhaustive verification."
2. **`WRITEUP.md`** (Contribution 1, the oldest document) understates
   Geneson's 3-neuron general-TLN example as merely producing a
   "non-minimal" fixed point. His actual result is a genuine nested
   **stable-stable** pair (both {1,2,3} and {2} are stable) — stronger
   than what we found in the CTLN case (where the smaller subsets are
   unstable). The LaTeX paper already states this correctly in Section
   6.1; only WRITEUP.md needs the fix.
3. **Both `WRITEUP.md` and `writeups/paper/writeup.tex` Section 6.2** say Geneson's
   minimality paper left the CTLN question "explicitly open." Checked the
   actual paper's conclusion (pages 9-11) in full: it ends on a
   declarative contrast, never poses a literal question. Should say
   "effectively open" / "natural and unaddressed," not "explicitly."
4. **The β>4 coverage gap** a reviewer flagged in the original n=5 search
   (only β∈(2.02,3.98) was tested, but β>4 with small t also reaches
   q<3) — **this one IS already fixed**, not just flagged:
   `code/n5_search/search_n5_largebeta.py` tested β up to 20000 and confirmed
   margin = exactly `1-β/2` throughout, no exceptions. Just need to fold
   this into the paper's Section 9 as a strengthening, not leave it as an
   unaddressed gap.

## Gotchas for whoever (fresh session or future me) continues this

- **sympy `Matrix.charpoly(z)` creates its OWN symbol named 'z',
  independent of any `z = sp.symbols('z', ...)` you declared yourself**
  if the assumptions don't match exactly (e.g. yours has
  `positive=True`, charpoly's doesn't). Substituting into YOUR z silently
  no-ops. Always use `z = cp.gens[0]` from the charpoly result itself, not
  a separately-declared symbol. This bit twice before being caught.
- **Stability (Routh–Hurwitz / eigenvalues of K) alone is NOT enough to
  flag a counterexample — you must ALSO check permitted-ness
  (K^{-1}·1 > 0 entrywise)**, every time, no exceptions. This caused two
  separate false alarms in this project (the "near-clique" spurious
  candidate in `asymptotic_analysis.py`, and the idx=28/42 scare in
  `h4_joint_check.py`). Both turned out to be stable-but-not-permitted,
  hence not real fixed points at all. `h4_final_check.py` is the corrected
  pattern to copy: always require both, together, before trusting a
  "positive margin" result.
- **Pickle + `str()` round-trip of sympy expressions is unreliable**
  across scripts (Python's `lambda` keyword collides with sympy's default
  charpoly variable name; symbol-assumption mismatches break `sympify`
  silently). Either keep everything in ONE script (simplest, what
  eventually worked for h3/h4), or serialize with `sp.srepr()` if you
  must split across scripts (also used successfully here).
- **K = I + βN + tJ convention**: N is the graph's "nonedge matrix"
  (N_ab=1 iff NO edge b→a), legal range is β>2, t>0, t(β-2)>1, and
  q = (β-1)t/(t+1) ranges continuously from 1 (at t=t_min) to β-1 (as
  t→∞) for fixed β. "Stable" in this K-convention means eigenvalues of K
  have **positive** real part (opposite of the usual Hurwitz convention;
  matches because the actual CTLN Jacobian is -εK).

## Natural next step

**SUPERSEDED — h=5 is closed. See `code/n5_h5/RESULTS.md` §10 for the real next
steps (write it up; optionally finish the two degenerate classes with an SOS
witness; check how far Lemmas A/B/C generalise past n=5).** Original note:

Attempt h=5 (r=0). Suggested approach based on what worked: first check
if the SAME cyclic-eigenvector trick generalizes at all when a cycle is
embedded in a larger h=5 structure (the other nodes not cleanly isolated
this time — unclear if the exact eigenvector argument survives this,
needs checking from scratch). If not, this will likely need either a
genuinely new idea, or accepting the existing exhaustive computational
search (`code/n5_search/search_n5_full.py` + `search_n5_largebeta.py`) as the
final word on h=5 and writing the paper's honest status accordingly
(closed-form for h≤4, exhaustive-computational for h=5, overall
"very strong evidence" rather than "theorem").
