# paper2 — the restructured writeup

`writeup2.tex` / `writeup2.pdf` (30 pp., compiles clean with `pdflatex`, run
it three times for refs/ToC). This supersedes `../paper/writeup.tex`; that
folder now carries a superseded banner but is otherwise left for reference.

## Added 2026-12-07 (second round)

Three new results went in, each closing an item the first round had left open:

* **§9.4, the e3 density bound** (Lemma 9.x + Theorem `thm:density3`). The
  e2 bound `L ≥ C(n,2)` is halved to `L ≥ C(n,2)/2` at *every* size, for
  graphs whose nonedge digraph has no directed triangle (`T=0`) and no excess
  of nonedge 2-paths over mutual nonedges (`σ ≤ nP`). The closed form
  `e3 = C(n,3) + β³T − (n−2)β²P + t[3C(n,3) − (n−2)βL + β²(σ−nP)]` is
  verified symbolically at n=4,5,6,7, and every step of its proof is
  machine-checked. Inside the n=5 funnel it kills 64 permitted classes that e2
  does not, dropping stage B's residue from 285 to 221. **Best part:** it
  explains why Geneson's counterexample escapes — L=11 clears the e3
  threshold of 8, and it survives only by violating the side conditions
  (T=4, Δ=16). So the nonedge *triangle count*, not density, is what to chase.
* **§10.5, Proposition `prop:cad`** — the two degenerate classes are closed by
  an exact sign-invariant decomposition of the quadrant (delineability +
  Sturm), replacing "we have evidence plus an exact resultant" with a decision
  procedure. The whole witness per class is the factorization of one integer
  polynomial plus **three Sturm root counts at three small rationals**
  (s = 1, 7/5, 2 and s = 1/3, 1/2, 1). It needs no SDP solver and is strictly
  more general than SOS — it decides the Motzkin polynomial, which is
  nonnegative but not a sum of squares. §10.6(4) therefore no longer records a
  residual gap of format.
* **`rem:precision`** gains a second trap, found while re-checking
  `search_n5_largebeta.py`: an *absolute* `1e-9` cutoff on the permittedness
  test drops 110 of the 707 ever-permitted classes at β=20000, all 110
  confirmed permitted by exact arithmetic. The paper never cited that script,
  so nothing moved; but it is a publishable warning of the same kind as the
  large-t one.

§12's future-directions list was rewritten accordingly: the SOS item is gone
(done, differently), the e3 item is gone (done), and what replaces them is e4
— for which the t⁰ part of every `e_k` is now in closed form at every n,
`Σ_{|S|=k} det((I+βN)_S) = Σ_j βʲ C(n−j,k−j) E_j(N)`, leaving only the t¹ part.

## What changed, and why

The old paper's §9 claimed n=5 as "strong evidence plus an asymptotic
obstruction," with an explicitly flagged gap at finite t. That gap is now
closed — see `../n5_h5/RESULTS.md` for the full computational record — so §9
had to be rewritten regardless. The restructure goes further: rather than
present n=5 as the result, the paper now leads with **three
size-independent, parameter-free obstructions** and presents n=5 as the
corollary that happens to settle the open case. Same work, better paper.

### Inherited essentially unchanged (§1–§8)
All the expository and literature material, Geneson's n=6 construction, the
minimality discussion, the non-minimal CTLN example, and the failed
nested-stable attempt. Three stale cross-references to the deleted
`sec:mechanism` label were repointed.

### New (§9–§12)
* **§9** The three obstructions, all stated for arbitrary size:
  - §9.1 Lemma (legal region ≅ positive quadrant) via β=2+s, t=(1+v)/s. This
    is the device that turns "prove an inequality on an awkward semialgebraic
    set" into "check signs of integer coefficients."
  - §9.2 **Feasibility**: a zero row of N forces a universal hub (needs only
    β>1). Corollary L ≥ m. Plus: permittedness is exactly decidable.
  - §9.3 **Density**: `e2 = C(m,2)(1+2t) − β²P − βtL`, hence
    **L ≥ C(m,2) ⟹ e2 < 0 on the whole legal region**. Equivalently: a stable
    full-support fixed point needs more than half its directed edges present.
  - §9.4 **Spectral**: any left eigenvector of N summing to zero gives an
    *exact*, t-free eigenvalue 1+βμ of K; `Re μ ≤ −1/2` is fatal everywhere.
    Invariant form via the Krylov complement. The old 3-cycle trick is the
    ℓ=3 special case, now with a complete proof.
* **§10** n=5: the squeeze 5 ≤ L ≤ 9, the audited elimination funnel
  (Table 10.2), the certificate format, the 13 stragglers including the two
  genuinely degenerate classes, and §10.6 a frank statement of logical status.
* **§11** Tightness: sup margin = 0 exactly, with a self-contained proof via
  an explicit extremal family whose characteristic polynomial factors; plus
  the floating-point precision trap as a published remark.
* **§12** Rewritten discussion with four concrete next steps.

### Claims fixed relative to the old paper
1. §9 no longer says "modulo one stated gap" about finite t — that is closed.
2. §6.2 now says the CTLN minimality question is *effectively* open
   ("natural and unaddressed"), not "an explicit open question." Checked
   against that paper's conclusion, which never poses it as a question.
3. §11.1 corrects the implication that the −1/2 cap is attained only by the
   h=3 three-cycle; it is attained at h=5 too.
4. Remark 11.x records the large-t floating-point failure mode, which
   produced a spurious "+1.0 margin everywhere" in our own first pass.
5. The claim "stability requires L ≥ h+1," used in the scripts under
   `../n5_proof_exact/` and never verified, is **not used anywhere**. It is
   now unnecessary.

## A framing correction, applied

An earlier draft (and an earlier verbal summary) said the three obstructions
"reduce a million graphs to 154 explicit cases, and only then does the machine
take over." **That was overstated** and is now fixed in four places (abstract,
intro, §10.3, §12). The accurate anatomy:

| does the work | classes | graphs | kind of work |
|---|---|---|---|
| Lemma 9.x (zero row) + Thm 9.y (L≥10) | 7,535 | 820,301 (78.2%) | inspection only — no arithmetic beyond counting |
| exact permitted-set determination | 1,787 | — | per-class, 1-variable exact root isolation |
| spectral lemma via Krylov complement | 131 | — | per-class exact rational linear algebra |
| certificates + 13 stragglers | 154 | — | machine-generated polynomial sign conditions |

So machine casework begins at 2,072 classes, not at 154. Also worth stating
honestly: the zero-row lemma explains 2,599 of the 4,386 never-permitted
classes (59%), not all of them.

The defensible framing — now what the paper says — is that the obstructions
eliminate the **(β,t) continuum**, not the graph count. The enumeration stays
exhaustive over all 9,607 classes; what the lemmas buy is that each class is
settled *exactly* instead of by sampling a two-parameter family.

## Everything stated as verified, was verified

Numbers in §9–§11 trace to scripts in `../n5_h5/`. Specifically checked
while writing: the e2 identity symbolically at m=4,5,6,7; the density
theorem brute-forced at m=6; Lemma C brute-forced at m=4,5,6; the
cycle-corollary share of Lemma B's reach (444/3,646 = 12.2%); the fatal
eigenvalue distribution (μ=−1 for 3,335 classes, μ=−1/2 for 208); and the
extremal family of §11.1 (permitted for all β>2, margin exactly 1−β/2 at
every t, char. poly factorization). The funnel partitions all 9,607 classes
with zero unaccounted — see `../n5_h5/FUNNEL.txt`.

## Known remaining weakness

~~The two degenerate classes of §10.5 have no certificate in the paper's own
format … a sum-of-squares witness would tidy it and needs an SDP solver.~~
**Resolved 2026-12-07** (see above): they are closed by Proposition
`prop:cad`, an exact decision procedure, and §10.6 no longer claims a residual
gap of format. All 9,607 classes now close by exact arguments of comparable
size.

What is left is genuinely outside the paper: the one external input, the
n≤4 theorem of Curto–Geneson–Morrison, which we take from the literature and
do not reverify (§10.6 item 1).
