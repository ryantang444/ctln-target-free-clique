# n=5, h=5 — and in fact all of n=5, closed

Work done 2026-12-05 in a fresh session. Everything here was re-derived
independently of `n5_proof_exact/` and `n5_search/`; where it contradicts or
corrects them, that is flagged explicitly.

> **Update 2026-12-07.** Four additions, all of them following up items this
> file's own §10 listed as next steps:
> * **§6b** — the two degenerate classes are now closed by an *exact decision
>   procedure* (`cad_exact.py`), not by resultants-plus-probing. The
>   SOS/SDP witness §10 asked for is **not needed**; no solver was installed.
> * **§3b** — the density bound is pushed from e2 to **e3**, halving the
>   threshold to `C(n,2)/2` at every n under two side conditions, and
>   explaining structurally why Geneson's n=6 example escapes (4 directed
>   triangles of nonedges).
> * **§8.6** — `search_n5_largebeta.py` re-checked. It is clean of the
>   large-t bug, but has a different one: an absolute `1e-9` permittedness
>   cutoff that silently drops 110 genuinely permitted classes at β=20000.
> * The stale documents (`paper/`, `n5_proof/PROOF.md`, `../../WRITEUP.md`) have
>   had §8's corrections applied (§10 item 4).
>
> **Update 2026-12-14 — `DEENUM.md`, three attempts at removing the
> enumeration.** §10 item 3 is done and then some: `closed_forms.py` puts every
> `e_k` (to e5) and every Hurwitz determinant into closed form in 12
> combinatorial statistics, and **Stage D's 141 machine certificates become one
> theorem** (154/154 agreement, residue exactly the 13 stragglers). Three
> things to carry forward:
> * **The density route has a ceiling.** The bare `e_k` threshold is
>   `C(n,2)/(k−1)`, saturating at `n/2`. `e6` and beyond cannot help.
> * **`D4 = D2·A − B² = −Res_z(h,g)`**, with `A = e3e4−e2e5`, `B = e1e4−e5`.
>   This *derives* everything §6 observed about the degenerate classes — the
>   `(w+e1)(even quartic)` factorisation, the simultaneous `D2=D3=D4=0`, the
>   squared degree-12 factor (it is exactly `Res_v(D2,B)`), and the CAD's
>   critical slices. It also closes **76966** in one line (`A < 0` everywhere)
>   and predicts in advance that exactly 74883 and 76900 are degenerate.
> * **It still does not close 74883/76900**, and `DEENUM.md` §3d records a new
>   trap: a 41×41 decade grid wrongly reports that it does.

## Headline

**The target-free clique conjecture holds at n=5.** Not "strong evidence" —
every one of the 1,048,575 nonzero nonedge matrices is eliminated by an
exact, t-free-or-polynomial argument. Concretely, of the 9,607 isomorphism
classes:

* **9,605** are closed by a *finite, hand-checkable certificate* (a sign
  condition on the coefficients of an explicit integer polynomial, a
  factorisation, or an exact eigenvalue identity).
* **2** (codes 74883, 76900) are closed by an exact but *degenerate*
  argument: the 4th Hurwitz determinant satisfies D4 ≤ 0 on the whole legal
  region with equality at a single isolated algebraic point. Since stability
  needs D4 > 0 **strictly**, these are not counterexamples either — and as of
  2026-12-07 they too have a short exact witness: a sign-invariant
  decomposition of the quadrant (§6b, `cad_exact.py`), whose certificate is
  three Sturm root counts at three small rationals. The SOS/SDP witness that
  §10 listed as the open item is **not needed**, and would not even be
  guaranteed to exist. See §6 and §6b.

h=5 was the open case and it is no longer the hard case: **permittedness, not
stability, is what kills 92.9% of h=5 classes (93.6% of h=5 graphs).** That
reframing is the main new idea. (An earlier draft of this line said "98.5%",
which was wrong — recomputed and corrected 2026-12-07. The per-class figure
for *all* h is 92.6%. Before quoting any of these, see §5b: permittedness is
a per-class exact computation, and Lemma C explains only 59% of it.)

## 1. Conventions (re-verified from scratch)

`N_ab = 1` iff there is **no** edge b→a (a≠b), zero diagonal.
`K = I + βN + tJ`. Legal: `β > 2, t > 0, t(β−2) > 1`.
*Permitted* means `x = K⁻¹1 > 0` entrywise; *stable* means every eigenvalue of
K has **positive** real part (the Jacobian is −εK). A counterexample is a
nonzero N that is both permitted and stable at some legal (β,t).

`h` = number of indices with a nonzero row **or** column of N; `r = 5−h` is
the number of hub vertices (bidirectionally joined to everyone).
`L` = number of 1s in N (= number of non-edges). `P` = number of unordered
pairs with `N_ab = N_ba = 1`.

Reparameterisation used throughout: `β = 2+s`, `t = (1+v)/s`. This is a
**bijection** from `s,v > 0` onto the legal region, and it is what makes
coefficient-sign certificates possible.

Independent census (`census.py`, `canon.py`), matching the old notes:

| h | r | graphs | classes |
|---|---|---|---|
| 2 | 3 | 30 | 2 |
| 3 | 2 | 540 | 13 |
| 4 | 1 | 19,305 | 202 |
| 5 | 0 | 1,028,700 | 9,390 |

## 2. Lemma A — permittedness is t-free (and it is the main filter)

By Sherman–Morrison, with `M = I + βN`,

    K⁻¹1 = (M⁻¹1) / (1 + t·1ᵀM⁻¹1),

so `K⁻¹1 > 0` ⟺ `M⁻¹1 > 0`, for every t>0. Permittedness therefore depends
only on β. By Cramer's rule `(M⁻¹1)_i = det(M_i)/det(M)` with both sides
integer polynomials in β, so "N is permitted at β" is an exact one-variable
sign condition. `permitted_exact.py` isolates every real root of the six
polynomials in (2,∞) and tests each resulting interval at an exact **rational**
interior point with exact integer arithmetic.

Result: only **707 of 9,607** classes (68,175 of 1,048,575 graphs) are ever
permitted at any β>2. For h=5 alone it is 668 of 9,390 — **92.9% of h=5 dies
on permittedness, before stability is ever considered.**

Cross-checked against an 800-point float sweep over β ∈ (2, 1e7]: the sweep
found 707 and the exact method 705; the two the exact method missed (71334,
74922) were caused by my rounding of root breakpoints. **The union is used
everywhere downstream**, so nothing is discarded on the strength of the
narrower result.

### Lemma C — a closed-form reason, and a free bound on L

From `x_i = 1 − β·Σ_{j∈R_i} x_j > 0` (where `R_i = {j : N_ij = 1}`):

* if `R_i ≠ ∅` then every `j ∈ R_i` has `x_j < 1/β`;
* if `R_i = ∅` then `x_i = 1` exactly.

So if row i of N is zero but column i is not, some i' has `i ∈ R_{i'}`, forcing
`x_i < 1/β < 1`, contradicting `x_i = 1`. Hence

> **a zero row of N forces i to be isolated in N** (i.e. a hub vertex).

For h=5 there are no isolated indices, so **every row of N is nonzero and
L ≥ 5**. Verified against all 1,048,575 graphs at seven values of β: zero
violations (`lemmaC.py`), and min L among h=5 survivors is exactly 5 as
predicted.

## 3. Theorem — L ≥ 10 is impossible (closed form, three lines)

Stability requires every elementary symmetric function `e_k` of the
eigenvalues to be positive. For `e2` the 2×2 principal minors give, for a
generic N (verified symbolically in `thm_L10.py`):

    e2 = 10(1+2t) − β²P − βtL

Substituting `β = 2+s, t = (1+v)/s` and multiplying by `s > 0`:

    s·e2 = −P s³ − 4P s² + (10 − 4P − L)s + (20 − 2L) + (20 − 2L)v − L s v

Every coefficient is ≤ 0 as soon as **L ≥ 10** (which also forces
`10−4P−L ≤ 0`), and the `−L s v` term is strictly negative. Hence

> **L ≥ 10 ⟹ e2 < 0 on the entire legal region ⟹ K is never stable.**

That is 616,666 of the 1,048,575 graphs (58.8%) in one inequality, at every h.
Combined with Lemma C: **any n=5, h=5 counterexample must have 5 ≤ L ≤ 9.**

A second, sharper version on β ≥ 3 (`s = 1+a`) gives coefficients
`30−3L−9P, 10−L−15P, −7P, −P, 20−3L, −L`, i.e.

> for β ≥ 3: `L ≥ 7` and `L + 3P ≥ 10` ⟹ e2 < 0.

(This is what closes code 76900 on two of its four charts.)

## 3b. The density bound at e3: half the threshold, at every n (added 2026-12-07)

The §3 theorem uses only e2. Pushing the same method to e3 **halves the
threshold at every ambient size** — the item §10 called "the one I'd actually
pursue". Derived and verified in `density_e3.py`.

Two more statistics of N are needed:

    T      = tr(N³)/3 = Σ_{|S|=3} det N_S     directed 3-cycles of nonedges
                                                (once per orientation)
    σ      = 1ᵀN²1 = Σ_b c_b r_b              directed 2-paths of nonedges
    Δ      = σ − nP

**Closed form (verified symbolically for a generic N at n = 4,5,6,7):**

    e3 = C(n,3) + β³T − (n−2)β²P
         + t[ 3C(n,3) − (n−2)βL + β²Δ ]

e3 is **affine in t** — because tJ has rank 1, so det(A + t·11ᵀ) = det A +
t·1ᵀadj(A)1 and every principal minor is affine in t. (The t² and t³ terms
cancel identically; the script checks deg_t e3 = 1.) The two coefficients come
out of: Σ_S det(I+βN_S) for the constant term, and the per-triple identity
1ᵀadj(I+βN_S)1 = 3 − βL_S + β²(off_S − P_S) for the linear one, where
off_S = Σ_{i≠j∈S}(N_S²)_{ij}; summing, Σ_S off_S = σ − 2P and Σ_S P_S =
(n−2)P, giving Δ. Each step is machine-checked.

Substituting β = 2+s, t = (1+v)/s and multiplying by s, the coefficients of
sⁱvⱼ are exactly

    s⁴: T                 s³: 6T − (n−2)P        s²: 12T − 4(n−2)P + Δ
    s¹: 8T − 4(n−2)P + C(n,3) − (n−2)L + 4Δ
    s⁰: 3C(n,3) − 2(n−2)L + 4Δ
    vs²: Δ              vs¹: −(n−2)L + 4Δ     vs⁰: 3C(n,3) − 2(n−2)L + 4Δ

> **THEOREM.** If **T = 0** and **σ ≤ nP**, then
> `L ≥ (3C(n,3) + 4Δ)/(2(n−2))` ⇒ e3 < 0 on the whole legal region.
> Since Δ ≤ 0 it suffices that
>
>     L ≥ 3C(n,3)/(2(n−2)) = C(n,2)/2
>
> — exactly **half** the e2 threshold, at every n: L ≥ 5 at n=5 (vs 10),
> L ≥ 8 at n=6 (vs 15), L ≥ 11 at n=7 (vs 21).

**What it is worth, measured rather than asserted.** The two side conditions
are real restrictions. Over all 1,048,575 nonedge matrices at n=5: T=0 holds
for 156,531, Δ≤0 for 51,537, both for 36,057. The full criterion fires on
**34,447**, of which **33,465 are not reached by the e2 theorem**; together
they close 650,131 graphs (62.0%) against 58.8% for e2 alone. Inside the
funnel the effect is sharper, because permittedness has already removed the
bulk: of the 707 ever-permitted classes, e2 kills 422 and e3 kills 72, of
which **64 are new** — so stage B's residue drops from **285 classes to 221**.

**Why Geneson's n=6 counterexample escapes — a structural read.** The criterion
must not fire on a genuinely stable graph, and it does not. His nonedge matrix
has

    L = 11,  P = 1,  T = 4,  σ = 22,  Δ = 16

so it fails *both* side conditions. Note L = 11 is below the e2 threshold of
15 but **above** the e3 threshold of 8: it is the side conditions, not the
density, that let it through. Contrapositively, any counterexample with
L ≥ C(n,2)/2 must contain a directed triangle of nonedges, or an excess of
nonedge 2-paths over mutual nonedges. Geneson's does both. That suggests the
nonedge triangle count, not density, is the thing to chase past e3.

**Also derived, for whoever pushes to e4:** for every k and every n,

    Σ_{|S|=k} det((I+βN)_S) = Σ_j βʲ C(n−j, k−j) E_j(N)

where E_j(N) is the sum of the j×j principal minors of N (E_0=1, E_1=0,
E_2=−P, E_3=T). Verified symbolically for all k at n=4,5,6. So the t⁰ part of
*every* e_k is already in closed form at every n; what is missing for e4 is
only the companion expression for Σ_{|S|=k} 1ᵀadj((I+βN)_S)1 in combinatorial
statistics of N. For k=4 that is a finite computation, not yet done.

## 4. Lemma B — the cycle trick, stated properly

The "3-cycle eigenvector trick" in `n5_proof_exact/h2_and_cycle.py` is a
special case of something much more general and not at all specific to
cycles, to h=3, or to n=5:

> **Lemma B.** If `aᵀN = μaᵀ` and `Σa = 0`, then
> `aᵀK = aᵀ + βμaᵀ + t(Σa)1ᵀ = (1+βμ)aᵀ` for **every** t.
> So `1+βμ` is an exact eigenvalue of K at every t; if `Re μ ≤ −1/2` its real
> part is `≤ 1 − β/2 < 0` for all β>2, and the graph is unstable everywhere
> on the legal region.

For `μ ≠ 0`, `Σa = 0` is equivalent to `a ⊥ N1` (the row-sum vector), since
`aᵀ1 = (1/μ)aᵀ(N1)`. The right object is the largest subspace of `1⊥`
invariant under right-multiplication by N, namely

    W = (Krylov(N,1))⊥ = {a : aᵀ1 = aᵀN1 = aᵀN²1 = … = 0},

and **every** eigenvalue of `N|_W` yields an exact t-free eigenvalue of K.
`lemmaB_krylov.py` computes W in exact rational arithmetic (and asserts
invariance). Special case `dim W = 2`, `μ` a primitive cube root of unity, is
exactly the old 3-cycle-with-two-hubs argument; `Re μ = −1/2` there, which is
why the old margin came out at exactly `1 − β/2`.

Coverage: Lemma B alone closes 3,646 of the 9,390 h=5 classes (38.8%) in
closed form, for all β>2 and all t. Within the funnel (after permittedness and
L≥10) it closes 131 more classes, and it is what finally closes the 8 h≤4
stragglers — for those, `charpoly(N|_W)` is `λ+1`, `λ²+λ`, or `λ³+2λ²+λ`, i.e.
**μ = −1 exactly**.

## 5. The funnel (`FUNNEL.txt`, reproducible)

| stage | tool | classes killed | graphs | remaining |
|---|---|---|---|---|
| A | not permitted (Lemma A, exact) | 8,900 | 980,400 | 707 |
| B | L ≥ 10 (e2 < 0, closed form) | 422 | 40,896 | 285 |
| C | Lemma B (exact t-free eigenvalue) | 131 | 12,864 | 154 |
| D | single all-nonpositive-coefficient Hurwitz certificate | 141 | 13,325 | 13 |
| E | Lemma B on the 8 h≤4 stragglers (μ = −1) | 8 | — | 5 |
| F | factored / multi-chart Polya certificates | 3 | — | 2 |
| G | exact degenerate-D4 argument (§6) | 2 | — | **0** |

Stage D searches `e2..e5` and the Hurwitz minors `D2,D3,D4`, substitutes
`β=2+s, t=(1+v)/s`, clears the positive power of s, and reports any quantity
whose `(s,v)` expansion has all coefficients ≤ 0 — a complete,
machine-independent witness. Distribution of which quantity fires:
`D3`:47, `e4`:45, `e3`:32, `e5`:12, `D4`:5.

Stage F certificates, for the record:

* **70118**: `−numer(D4) = 2·(4s³ − s²v + 15s² + 12sv + 20s + 8v + 8)²
  ·(4s⁴ + 11s³v + 27s³ + 60s²v + 68s² + 40sv² + 116sv + 76s + 30v² + 60v + 30)`
  — a perfect square times an **all-positive-coefficient** polynomial. So
  D4 ≤ 0 on the whole legal region. (This is the cleanest certificate in the
  whole project.)
* **76966, 79298**: `−numer(D4)` has all v-coefficients positive on s>0
  (Sturm), hence D4 < 0 everywhere.

## 5b. Anatomy: what is by hand and what is by machine

Added 2026-12-07 after a framing check, because the §5 table alone invites an
overstatement I made and had to retract. **Machine casework begins at 2,072
classes, not at 154.**

| does the work | classes | graphs | kind of work |
|---|---|---|---|
| Lemma C (zero row) + `L≥10` theorem | 7,535 | 820,301 (78.2%) | inspection only, no arithmetic beyond counting |
| exact permitted-set determination | 1,787 | — | per-class, 1-variable exact root isolation |
| Lemma B via Krylov complement | 131 | — | per-class exact rational linear algebra |
| certificates + 13 stragglers | 154 | — | machine-generated polynomial sign conditions |

Two specifics worth not forgetting:

* **Stage A is not Lemma C.** Lemma C explains only 2,599 of the 4,386
  never-permitted classes (59%). The other 1,787 die to a computation that
  cannot be replaced by a sentence.
* **Lemma B is not free either** — it needs `spec(N|_W)` per class. Cheap and
  exact, but a computation, not an inspection.

The defensible framing, and the one `../../writeups/paper2/` uses: **the three obstructions
eliminate the (β,t) continuum, not the graph count.** The enumeration stays
exhaustive over all 9,607 classes throughout. What the lemmas buy is that
each class is settled *exactly* rather than by sampling a two-parameter
family — which matters enormously here, because by §7 the margin's supremum
is exactly 0, so a grid search has no gap to exploit and would prove nothing
between its points.

So: *a computer-assisted proof, exhaustive over 9,607 classes, in which every
step is exact because three structural lemmas remove the parameter
continuum.* Not a proof readable end-to-end by hand.

## 6. The two genuinely degenerate classes (74883, 76900)

These resisted everything, and the reason turned out to be structural and
worth recording.

At `β = 3.35418598161461, t = 2.85790076023169` (code 74883) the eigenvalues
of K are

    19.2895038,  ±1.541752475 ± 2.682949179i

— a quartet **exactly symmetric about the imaginary axis**, plus a real root.
The characteristic polynomial there factors as `(w+r)(w⁴ + Aw² + B)`: a real
root times an **even** quartic. That forces `e3 = e1e2` and `e5 = e1e4`, hence
`D2 = D3 = D4 = 0` **simultaneously**. An even quartic always has roots in ±
pairs, so such a K is never stable — but every Hurwitz determinant degenerates
at that point, which is precisely why no coefficient-sign, Polya, or
nonnegative-combination certificate can exist: they all witness *strict*
positivity, and `−numer(D4)` here is only *nonnegative, with a touching zero.*

Established exactly (`degenpt.py`, `exactzero.py`):

* Eliminating v from `{numer(D4)=0, ∂/∂v=0}` and from `{numer(D4)=0, ∂/∂s=0}`,
  the gcd of the two resultants is

      640 s¹² (s+2)¹² · (9s¹² + 168s¹¹ + 942s¹⁰ + 1078s⁹ − 3704s⁸ − 9952s⁷
                         + 2912s⁶ + 25376s⁵ + 8000s⁴ − 34560s³ − 13568s²
                         + 18432s + 9216)²

  The degree-12 factor appears **squared** — the exact algebraic signature of a
  double (touching) zero. Its relevant positive root is
  `s = 1.3541859816130821`, agreeing with the independently located numeric
  minimum of `−numer(D4)` to 11 digits.
* For 76900 the same computation gives
  `(27s¹² + 462s¹¹ + 2895s¹⁰ + 8456s⁹ + 12512s⁸ + 5152s⁷ − 6608s⁶ − 1920s⁵
   + 13824s⁴ + 2048s³ − 18688s² − 6144s + 4096)²`, root
  `s = 0.8796152231086649`.
* `numer(D4) ≤ 0` at **all 16 points** of rings of radius 1e−2, 1e−3 and 1e−4
  about each point (`around.py`) — so it is a touching maximum at 0, **not** a
  sign-changing curve. There is no region where D4 > 0.
* `numer(D4) ≤ 0` at all 17,423 exact-rational grid points (`holdout_probe.py`),
  and `−numer(D4) > 0` at all 96,000 points of a 60-digit log–log sweep
  (`holdout_hunt.py`); at no point in any sweep do all Hurwitz conditions hold.
* `numer(D4)` is irreducible over ℚ with `gcd(f, f_s, f_v) = 1`, consistent
  with an isolated (not curve) zero.

**Conclusion for these two: D4 ≤ 0 everywhere on the legal region, with
equality only at one isolated algebraic point, where the eigenvalues are
explicitly ±1.5418 ± 2.6829i (min real part −1.54). Not counterexamples.**
What is missing is only a *certificate format* for
nonnegativity-with-a-touching-zero (an SOS/Positivstellensatz witness would do
it); the conclusion itself is not in doubt.

## 6b. The degenerate classes, closed exactly (added 2026-12-07)

§6 established D4 ≤ 0 for 74883/76900 by exact resultants plus extensive
probing, and §10 listed an SOS/Positivstellensatz witness (needing an SDP
solver) as the way to finish. **That is no longer the open item: the question
is now decided outright**, by `cad_exact.py`, with no solver and no sampling.

The method. Let f = −numer(D4) ∈ ℤ[s,v] and decide f ≥ 0 on the quadrant
s,v > 0 directly:

* let `lc(s)` be the leading coefficient of f in v, `d(s) = disc_v(f)`, and
  `f0(s) = f(s,0)`; put **Crit = sqfree(lc · d · f0)**;
* by **delineability** (the standard CAD fact: where lc, disc and the trailing
  coefficient are all nonzero, the real roots of f(s,·) are simple, stay
  bounded and cannot cross v=0), the *number* of real roots of f(s,·) in v>0
  is constant on each connected component of (0,∞) \\ Z(Crit);
* so isolate the positive real roots of Crit and take **one rational sample
  per component**. If f(c,v) has no root in v>0 and is positive at one point,
  f > 0 on that whole component × (0,∞), which is connected;
* if that holds on every component, f > 0 off finitely many slices, hence
  **f ≥ 0 everywhere by continuity**. Stability needs D4 > 0 *strictly*, so
  D4 ≤ 0 kills the class.

Everything is integer arithmetic: root isolation, Sturm counts, rational
evaluation. The sample points are *proposed* from floats and then **verified
exactly** by Sturm counts to lie one per component, so no step rests on the
floats.

The witnesses, in full:

| code | Crit: factor degrees | positive roots of Crit | samples | roots of f(c,·) in v>0 | verdict |
|---|---|---|---|---|---|
| 74883 | 1, 6, 12, 12, 14 | 1.3541859816…, 1.4009308846… | s = 1, 7/5, 2 | 0, 0, 0 (f>0) | D4 ≤ 0 |
| 76900 | 1, 6, 12, 12, 14 | 0.3460815924…, 0.8796152231… | s = 1/3, 1/2, 1 | 0, 0, 0 (f>0) | D4 ≤ 0 |

Two things worth noting:

* **The procedure rediscovers the degenerate points by itself.** s = 1.35418598…
  and s = 0.87961522… — found in §6 as the double zeros of the resultant —
  appear here independently, as positive roots of Crit, i.e. as the critical
  slices. Equality is confined to them.
* **It decides strictly more than SOS can.** The self-test (`--selftest`)
  includes the Motzkin polynomial `s⁴v² + s²v⁴ − 3s²v² + 1`, nonnegative but
  famously *not* a sum of squares: the procedure handles it. So the SOS route
  was not merely unavailable here, it was never guaranteed to work.

Run uniformly on all five hard h=5 classes, it closes **all five** on D4
(70118, 76966, 79298 included — their hand-found factorizations from stage F
are prettier but unnecessary), and for 76966/79298 it returns the stronger
verdict D4 < 0 *strictly* (Crit has no positive root, so the quadrant is one
cell).

Validation (`validate_cad.py`, all passing):
* **soundness** — every `nonpos` verdict re-probed at 425 points spanning 12
  orders of magnitude in 50-digit mpmath; max of numer(D4) over the probe is
  ≤ −3840 in every case, never positive;
* **agreement** — on 25 of the 114 classes that `certs.py` closed with a
  coefficient-sign certificate, `cad_exact` independently reaches the same
  verdict on the same quantity: 25/25, 0 disagreements;
* **the equality really is attained** — −numer(D4) evaluates to 1.0e−16 and
  9.3e−18 at the two degenerate points, against ~4,600 and ~8,200 at points
  0.01 away.

Two edge cases the self-test caught in the first implementation, both fixed:
a *curve* of touching zeros (70118's f = 2·(cubic)²·(positive), where the cubic
vanishes for s > 6+√44) was misread as a sign change until even-multiplicity
factors were divided out; and a v-free f fell through to a `degenerate`
verdict instead of being decided as a univariate problem.

## 7. Sharpening of an earlier claim: the bound is tight, sup = 0

`dense_scan_safe.py` scans all 9,607 classes over the legal region with
β ≤ 1e4 and t ≤ 1e6. Max margin among permitted points:

| h | max margin |
|---|---|
| 2 | −1.000000999 |
| 3 | −0.000000500 |
| 4 | −0.000000500 |
| 5 | −0.000000499 |

attained at `β = 2.000001`, where `1 − β/2 = −0.0000005`. So:

* the supremum of the stability margin over the legal region is **exactly 0**,
  approached as β→2⁺ and **never attained**. There is no uniform gap, which is
  why every step above had to be exact rather than perturbative;
* **the `1 − β/2` cap is attained at h=5 too** (class 109731, L=9), not only by
  the h=3 three-cycle. The old note implying the extremal graph is the
  cyclic h=3 one is too narrow.

## 8. Corrections to the earlier work in this project

1. **A real gap in the "h≤4 is closed" claim.** h=4 has **202** isomorphism
   classes, but `h4_combined.py` enumerates 171 (L∈{5..12}) plus the L=h=4
   cycle cases; h=3 has **13** classes against the 6 (L∈{4,5,6}) plus the
   3-cycle in `h3_combined.py`. The ~37 unaccounted classes (h=3 with L=2,3;
   h=4 with L=2,3,4) were covered only by the imported claim "stability
   requires L ≥ h+1", which is cited to Geneson's eq. (27) derivation and was
   never verified here. **My pipeline never uses that claim**, and closes all
   217 h≤4 classes independently — so the claim is now moot rather than
   load-bearing. It should simply be dropped from the paper.
2. **h=4's 28 numerically-closed classes now have exact certificates.** All 30
   of the permitted, L≤9, h=4 classes close via Stage D or Lemma B; none now
   rests on dense sampling.
3. **Floating-point eigenvalues at large t are unusable, and this bit me.** My
   first scan (`dense_scan.py`, kept deliberately) pushed t to ~1e15, where the
   O(1) part of `K = I + βN + tJ` falls below double-precision resolution
   against `tJ`. It reported a margin of exactly **+1.0** for every class,
   h=2 included — i.e. a fake counterexample everywhere. Any large-t claim must
   be exact (Lemma B, or Hurwitz polynomial identities), never numeric.
   `n5_search/search_n5_largebeta.py` sweeps β to 20000; it has now been
   re-checked (item 6).
4. The STATUS.md table's "h=5 NOT ATTEMPTED … genuinely unknown whether it
   closes at all this way" can be replaced by the funnel in §5.
5. STATUS.md says h=3's L=h=3 case is handled by the eigenvector argument and
   separately that L≥h+1 is needed — these overlap, another sign the L≥h+1
   claim was doing unexamined work.

### 6. `search_n5_largebeta.py` re-checked — clean of the large-t bug, but it has a *different* one (added 2026-12-07, `recheck_largebeta.py`)

The flag on this script was that it might share dense_scan.py's large-t
precision failure. **It does not**, and the reason is structural: its t-ceiling
is t_q3 = 3/(β−4), which *shrinks* as β grows, so the largest t anywhere in
the sweep is **5.994** — a factor of 7.5×10¹⁴ below the ~1/ε ≈ 4.5×10¹⁵ where
the O(1) part of K is lost. Checked, not assumed: the float64 margin was
compared against a 50-digit reference (exact rational charpoly + mpmath root
isolation) at the sweep's own grid points, 40 classes × 16 β × 3 t each, worst
*relative* disagreement 3.2×10⁻⁸.

**But the re-check found a real defect of another kind.** The script keeps a
graph only if every entry of x = (I+βN)⁻¹1 exceeds a *fixed absolute*
`EPS_POS = 1e-9`. The entries of x themselves decay with β, so:

| β | classes passing the cutoff | smallest positive entry | permitted but cut |
|---|---|---|---|
| 4.5 | 685 | 1.6e−3 | 0 |
| 100 | 685 | 9.8e−9 | 0 |
| 1000 | 594 | 1.0e−12 | 91 |
| 20000 | 575 | 6.2e−18 | 110 |

At β = 20000 it **silently drops 110 of the 707 ever-permitted classes** — and
exact rational arithmetic confirms all 110 *are* permitted (x > 0 entrywise).
So the script written to close a β>4 coverage gap has a coverage gap of its
own, and must **not** be quoted as having closed that gap. An absolute
threshold on a quantity that decays like β⁻ᵏ is a coverage gap disguised as a
filter.

Nothing rests on this: permittedness is exactly decidable and t-free (Lemma A),
L≥10 and the new e3 bound are closed form, and the 1−β/2 cap is Lemma B's
theorem rather than that script's measurement. The script is corroboration,
not evidence. (The paper never cited it; `rem:precision` in `../../writeups/paper2/` now
records both traps.)

## 9. Files

```
n5_h5/
├── RESULTS.md              <- this file
├── FUNNEL.txt              <- the reproducible elimination table of §5
├── census.py, canon.py     <- independent census; S_5 canonical forms (9,607 classes)
├── lemmaC.py               <- Lemma C, brute-forced against all 2^20-1 graphs
├── thm_L10.py              <- the L>=10 theorem, symbolic + brute force
├── permitted_exact.py      <- exact permitted sets (Cramer + exact rational probes)
├── lemmaB.py               <- Lemma B, verified against true eigenvalues of K
├── lemmaB_krylov.py        <- Lemma B via the invariant subspace W (exact)
├── certs.py                <- Stage D: all-nonpositive-coefficient certificates
├── certify_pos.py, fastpos.py, certify_byv.py, certify_strip.py,
│   box_cert.py, box_cert2.py, bisect_fast.py   <- positivity primitives
│                              (factorisation, Polya, charts, sector splits,
│                               Sturm coefficient-wise, interval boxes)
├── holdout_*.py            <- the 5 hard h=5 classes: probes, LP, Polya, top forms
├── around.py, degenpt.py, exactzero.py  <- the §6 degeneracy analysis
├── cad_exact.py            <- §6b: the exact quadrant decision procedure
│                              (delineability + Sturm); `--selftest` included
├── validate_cad.py         <- soundness probe + agreement with certs.py
├── density_e3.py           <- §3b: the e3 density bound, general n
├── recheck_largebeta.py    <- §8.6: re-check of search_n5_largebeta.py
├── dense_scan.py           <- KEPT AS A WARNING: the large-t precision failure
├── dense_scan_safe.py      <- the corroborating scan inside a safe envelope
└── *.npy, *.pkl            <- saved intermediates
```

## 10. What I would do next

1. **Write it up.** DONE — `../../writeups/paper2/writeup2.tex`, 30 pp., compiles clean.
   Leads with the three general lemmas; n=5 is the corollary. Read §5b above
   before describing the proof's strength to anyone.
2. ~~**Close §6 properly** with an SOS/Positivstellensatz witness.~~ **DONE
   2026-12-07, and without an SDP solver** — see §6b. The sign-invariant
   decomposition decides it exactly, and is strictly more general than SOS
   (it handles the Motzkin polynomial, which is not a sum of squares). No
   solver is needed and none should be installed for this.
3. ~~**PARTLY DONE (§3b).**~~ **DONE 2026-12-14 — see `DEENUM.md`.** The e4
   `t¹` part is derived at general n, and in fact every `e_k` up to e5 and
   hence D2, D3, D4 are now closed-form in 12 combinatorial statistics; Stage D
   reproduces 154/154 as a theorem rather than machine output. **But the
   direction has a proved ceiling:** the bare `e_k` threshold is
   `C(n,2)/(k−1)`, so the method saturates at `C(n,2)/(n−1) = n/2` and can
   never exclude a Geneson-like graph. Do not invest in `e6` or larger n by
   density — chase the triangle/Δ side conditions, as §3b already concluded.
   (The earlier guess of an `n−1`-type bound was wrong; the e2 threshold is
   `L ≥ C(n,2)`.)
4. **DONE 2026-12-07.** `paper/writeup.tex` carries a superseded banner and
   the §6.2 "explicitly open" → "effectively open" fix; `n5_proof/PROOF.md` is
   retitled "Towards n=5…" with a banner naming both of its defects;
   `../../WRITEUP.md` now states Geneson's 3-neuron example correctly (a nested
   stable–stable pair). The L≥h+1 claim is dropped, not repaired, in all
   three.
