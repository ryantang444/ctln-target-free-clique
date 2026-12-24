# arXiv submission package

Everything needed to submit the CTLN paper. **Upload `ctln-n5.tex` and nothing
else** — arXiv compiles the source itself.

| file | role |
|---|---|
| `ctln-n5.tex` | the manuscript. Single self-contained file; upload this |
| `ctln-n5.pdf` | local build, for checking only — do **not** upload |
| `ABSTRACT.txt` | paste into the web form's abstract box (1,882 of 1,920 chars) |

## How this differs from the repository version

The manuscript is `../paper2/writeup2.tex` with two changes:

1. `\author{Ryan Tang \\ New York University}` — the repository version has an
   empty author field.
2. **The coda is removed.** "What AI's Entry into Mathematics Means" is a
   personal reflection; it stays in the repository version and is not
   part of the manuscript (31 pp.; repository version 32 pp.).

Nothing else differs. Edit `../paper2/writeup2.tex` and re-derive this file
rather than editing both.

## Verified

- Compiles **standalone in an empty directory** with only the `.tex` present —
  three `pdflatex` passes, no errors, **0 undefined references**, 31 pages.
- Packages are all in arXiv's TeX Live: `geometry`, `amsmath/amssymb/amsthm`,
  `graphicx`, `xcolor`, `enumitem`, `booktabs`, `tikz`
  (`arrows.meta,positioning,calc`), `hyperref`.
- No `\input`, no `\includegraphics`, no external `.bib` — all figures are
  TikZ, bibliography is an inline `thebibliography` with 10 entries.
- Author line and the repository URL both render on page 1.

## Form fields

**Title**
> Three Obstructions to Stable Non-Clique Fixed Points in Combinatorial
> Threshold-Linear Networks, and the Target-Free Clique Conjecture at n = 5

**Authors**
> Ryan Tang (New York University)

**Abstract** — paste `ABSTRACT.txt` verbatim. Plain ASCII, no LaTeX macros,
no braces or dollar signs; checked.

**Categories**
- Primary: **math.DS** (Dynamical Systems)
- Cross-list: **math.CO** (Combinatorics), **q-bio.NC** (Neurons and Cognition)

The Curto–Morrison CTLN literature sits across math.DS and q-bio.NC, so the
cross-list to q-bio.NC is what reaches the readers who want this.

**Comments field** (optional but worth using)
> 31 pages. Computer-assisted proof; code and data (and a partial Lean 4
> formalization) at https://github.com/ryantang444/ctln-target-free-clique

**MSC classes** (optional) — 05C20, 37N25, 92B20

## Before you submit — three things

### 1. Endorsement

This is the actual gate, not the upload. arXiv requires first-time submitters
to most math archives to be **endorsed** by someone who has published there
recently. Register with your NYU address first — institutional addresses are
sometimes auto-endorsed — but as an undergraduate with no prior submissions you
will probably need a faculty endorser in math.DS or math.CO. The course
instructor is the natural ask. Allow time for this.

### 2. Generative-AI disclosure — DONE in the manuscript (Acknowledgments)

Read **arxiv.org/help/policies** for the current wording before submitting;
the policy changes and should be read first-hand rather than paraphrased. The
work was done with substantial AI assistance, and that should be disclosed as
the policy directs.

Two things already in the paper help here rather than hurt: §10.6 grades
precisely which claims are closed-form theorems, which are per-class exact
computations, and which are machine-generated certificates, and it says
exactly how little the Lean project covers.

### 3. The one external input

The result rests on Curto–Geneson–Morrison Theorem 1.6, which is **not**
re-proved here. Its *statement* has been checked against arXiv v3
(arXiv:1909.02947); its *proof* has not been independently verified. The paper
says so in §10.6 — be ready to answer it, because it is the first thing a
careful reader will ask.

## After acceptance

arXiv assigns an identifier within a day or two of passing moderation. Once it
exists, add it to:

- the repository `README.md`
- `../paper2/writeup2.tex`, so the repository version cites its own preprint
