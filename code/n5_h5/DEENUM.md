# Towards n=5 without enumeration — three attempts, honestly scored

Work done 2026-12-14, following the three directions proposed for removing the
exhaustive enumeration from the n=5 proof. Everything below is reproduced by

```sh
cd n5_h5
PYTHONPATH=. python3 closed_forms.py        # Direction 1   -> closed_forms.log
PYTHONPATH=. python3 case_split.py          # Direction 2   -> case_split.log
PYTHONPATH=. python3 degenerate_identity.py # Direction 3   -> degenerate_identity.log
```

Each script asserts its own claims and exits non-zero if any fails. All three
pass.

## Scorecard

| direction | verdict |
|---|---|
| 1. push the density trick past triangles | **succeeded, and further than asked** — but it adds *no* coverage |
| 2. structural case split on a rock-paper-scissors triangle | **hypothesis refuted**; correct replacement found; the compression route is closed |
| 3. explain the exact zero | **paid off** — the identity exists, and it closes one more class outright |

**The one-sentence answer to "can we get it without enumeration?"** Not yet, and
there is now a measured ceiling on the main route: the elementary-symmetric
density method saturates at `L ≥ C(n,2)/(n−1) = n/2` and can never do better.
What *has* changed is the character of the casework — Stage D's 141
machine-generated certificates are now instances of a closed-form theorem, so
the tail of the funnel is readable rather than merely machine-checkable. The
graph count is unchanged: still exhaustive over 9,607 classes, with 13 named
exceptions.

---

## Direction 1 — the density obstruction, to e4 and beyond

### 1a. The open item is closed

`RESULTS.md` §3b put `e2` and `e3` in closed form and left as the open item
"the companion expression for the `t¹` part, i.e. for
`Σ_{|S|=k} 1ᵀadj((I+βN)_S)1`, in combinatorial statistics of N. For k=4 that is
a finite computation, not yet done." It is now done, at **general n**:

```
F_4(β) := Σ_{|S|=4} 1ᵀ adj((I+βN)_S) 1
        = 4C(n,4) − C(n−2,2)·L·β
          + [ −2C(n−2,2)·P + (n−3)·Π ]·β²
          + [ DE + (n−3)·T − Π₃ ]·β³
```

verified symbolically against true 4×4 principal minors for generic N at
**n = 4,5,6,7**. Hence

```
e4 = C(n,4) − C(n−2,2)Pβ² + (n−3)Tβ³ + E₄β⁴ + t·F_4(β),   E₄ = PP − C4.
```

**Why the computation terminates.** `det` and the cofactors of `I+βN` are
multilinear in the entries `N_ij`, so the coefficient of `βʲ` is a sum of
degree-j monomials in *distinct* entries — for a 0/1 matrix, the indicator that
a particular j-edge digraph sits inside N. Relabelling invariance forces the
coefficient to depend only on the **isomorphism type** of that j-edge digraph,
and a motif spanning r vertices lies in exactly `C(n−r, k−r)` of the k-subsets.
So `c_τ` is a universal integer, readable off at `n = k` where every binomial
is 1. The script asserts the consistency check this framework implies — every
monomial of a given iso type must carry the same coefficient — and it holds.

New statistics beyond §3b's `L, P, T, σ`: `Π` (2-paths with distinct ends,
= σ−2P), `Π₃` (3-paths on 4 distinct vertices), `DE` (digon plus a disjoint
edge), `PP` (disjoint digon pairs), `C4` (directed 4-cycles).

### 1b. The general threshold, and the ceiling

Universally, `F_k(β) = k·C(n,k) − C(n−2,k−2)·L·β + O(β²)` (verified for
k = 2…5, n = k…7). The binding `s⁰` coefficient is `F_k(2)`, so with the other
motif statistics set to zero,

> **`L ≥ k·C(n,k) / (2·C(n−2,k−2)) = C(n,2)/(k−1)`**

since `C(n,k)/C(n−2,k−2) = n(n−1)/(k(k−1))`. So the bare thresholds are

| | e2 | e3 | e4 | e5 | e6 |
|---|---|---|---|---|---|
| threshold | `C(n,2)` | `C(n,2)/2` | `C(n,2)/3` | `C(n,2)/4` | `C(n,2)/5` |

The `e2 → e3` halving reported in §3b is the first step of one pattern, and
**the method saturates**: as `k → n` the threshold tends to
`C(n,2)/(n−1) = n/2`, so no `e_k` can ever demand fewer than `n/2` nonedges.
That is a hard ceiling on this direction — worth knowing before investing in
`e5`, `e6`, … at larger n. It also sharpens §3b's reading of Geneson's escape:
at n=6 the bare `e6` threshold is already `L ≥ 3`, far below his `L = 11`, so
density was never going to exclude his graph. Only the side conditions can, and
the triangle count is what they are about.

### 1c. All of e1…e5, hence all of D2, D3, D4

Pushing the same extraction to k=5 gives every elementary symmetric function at
n=5 in closed form (all verified against true principal minors, 25/25 each):

```
e1 = 5(1+t)
e2 = 10(1+2t) − β²P − βtL
e3 = 10 + β³T − 3β²P + t[30 − 3βL + β²(Π−3P)]
e4 = 5 − 3Pβ² + 2Tβ³ + (PP−C4)β⁴
     + t[20 − 3Lβ + (2Π−6P)β² + (DE+2T−Π₃)β³]
e5 = 1 − Pβ² + Tβ³ + (PP−C4)β⁴ + (det N)β⁵
     + t[5 − Lβ + (Π−3P)β² + (2T+DE−Π₃)β³ + (PP−C4−DP−TE+Π4)β⁴]
```

(`DP` = digon plus disjoint 2-path, `TE` = triangle plus disjoint edge,
`Π4` = 4-paths on 5 distinct vertices.) Since the Hurwitz determinants are
polynomials in the `e_k`, **D2, D3 and D4 are now closed-form too.**

### 1d. Stage D is a theorem — but adds nothing

Running the closed-form coefficient-sign criteria over all 154 Stage-C
survivors and comparing against the per-matrix certificates in
`h5_certs.pkl` / `low_h_certs.pkl`:

> **154/154 agreement, 0 disagreements**, residue exactly the 13 named
> stragglers `[819, 4915, 4917, 4919, 13107, 13109, 13110, 13111, 70118,
> 74883, 76900, 76966, 79298]`.

The correspondence is exact class-for-class, not merely in count: the sharp e3
criterion fires on precisely the 32 classes Stage D closed via `e3`, and the e4
criterion on precisely the 45 it closed via `e4` — symmetric difference empty in
both cases.

**So this adds no coverage whatsoever.** What it changes is the *kind* of
object the proof rests on: 141 machine-generated polynomial certificates become
instances of one theorem, a sign condition on explicit polynomials in 12
integer statistics of the nonedge digraph. A referee can now re-derive any
single class from a table of twelve numbers instead of trusting a generated
certificate. That is the real gain, and it should be described that way rather
than as progress on the count.

---

## Direction 2 — structural case split

### 2a. The triangle hypothesis is false

> Of the 119 h=5 classes surviving Stage C, **39 have `T = 0`** — no directed
> triangle of nonedges anywhere. The hypothesis "the survivors basically all
> contain a rock-paper-scissors triangle" is wrong by a third.

### 2b. What is true instead, and a sharpening of the e3 bound

§3b states the e3 theorem as `T=0, σ≤nP, L ≥ C(n,2)/2`. At n=5 that last reads
`L ≥ 5` — but **Lemma C already gives `L ≥ 5` for every permitted h=5 graph**,
so at n=5 the density hypothesis is *free* and the theorem collapses to a purely
structural statement:

> **Corollary.** For a permitted h=5 graph, `T = 0` and `Δ ≤ 0` together imply
> `e3 < 0` on the whole legal region. No density hypothesis.

(Verified: 4,797 permitted h=5 graphs satisfy the hypotheses, 0 violations over
9 legal points each, and 60/60 sampled classes carry the
all-nonpositive-coefficient certificate. The permitted-graph count lifts to
68,175, matching `RESULTS.md`.) Hence the correct dichotomy:

> every permitted h=5 graph surviving e2 and e3 has **`T > 0` or `Δ > 0`** —
> a nonedge triangle, *or* an excess of nonedge 2-paths over mutual nonedges.

Measured: 97/97 of the h=5 classes left after the sharp e3 criterion satisfy it,
and **17 of them have `T = 0` with `Δ > 0`** — exactly the cases the triangle
hypothesis misses.

### 2c. The cycle lemma

Lemma C makes every row of N nonzero, so the nonedge digraph has minimum
out-degree ≥ 1, so it contains a directed cycle:

> **Lemma.** The nonedge digraph of every permitted h=5 graph contains a
> directed cycle of length 2, 3, 4 or 5. (Verified: 0 acyclic among the 707.)

This nearly gives the readable 4-way split, because a *pure* k-cycle of nonedges
contributes left eigenvalues at the k-th roots of unity, and Lemma B's fatal
threshold `Re μ ≤ −1/2` is met for k = 2 (`−1`), k = 3 (`−1/2`, exactly on the
boundary) and k = 5 (`−0.809`) but **not** for k = 4 (`Re μ = 0`). So length 4
is the one structurally safe girth. Girth distribution:

| set | girth 2 | 3 | 4 | 5 |
|---|---|---|---|---|
| 707 permitted | 677 | 26 | 3 | 1 |
| 154 survivors | 134 | 18 | 2 | — |
| 122 after sharp e3 | 102 | 18 | 2 | — |

But girth does not split them: 102 survivors have girth 2, where a pure digon
would be fatal. What decides is whether the cycle's eigenvector is **admissible**
— whether it lies in the Krylov complement `W = {a : aᵀ1 = aᵀN1 = … = 0}` — and
that is per-class exact linear algebra, not an inspection. So this does not
reach "tens of readable cases".

### 2d. A negative result, recorded so it is not retried

Since every criterion depends on the graph only through 12 integer statistics,
one is tempted to enumerate realisable **statistic vectors** rather than graphs.
It does not compress:

> 707 permitted classes → **641** distinct statistic vectors;
> 154 survivors → **147** distinct vectors (multiplicities 1:141, 2:5, 3:1).

The statistics are very nearly injective on exactly the set where compression
was wanted. This route is closed.

---

## Direction 3 — explaining the exact zero

### 3a. The identity

Write the stability polynomial (K is stable iff this is Hurwitz) and split it
into even and odd parts in w:

```
p(w) = w⁵ + e1w⁴ + e2w³ + e3w² + e4w + e5 = h(w²) + w·g(w²)
h(z) = e1z² + e3z + e5,        g(z) = z² + e2z + e4
```

Both parts are **quadratics** in `z = w²`. With `A := e3e4 − e2e5`,
`B := e1e4 − e5` and `D2 = e1e2 − e3`, one has exactly:

> **`D3 = e3·D2 − e1·B`**
> **`D4 = D2·A − B² = −Res_z(h, g)`**

### 3b. What it explains

`RESULTS.md` §6 recorded four things as observations without deriving them. All
four follow:

1. **The `(real root) × (even quartic)` factorisation.** `h` and `g` are
   proportional (`h = e1·g`) precisely when `e3 = e1e2` and `e5 = e1e4`, i.e.
   when **`D2 = 0` and `B = 0`**. There
   `p(w) = (w + e1)(w⁴ + e2w² + e4)` identically. An even quartic has its roots
   in ± pairs, so two have negative real part — **the degenerate point is not a
   stable point, in one line**, replacing §6's rings of radius 1e−2/1e−3/1e−4,
   its 17,423-point rational grid and its 96,000-point log–log sweep.
2. **The simultaneous vanishing of D2, D3, D4.** Forced, not coincidental:
   `D2 = 0` directly, `D3 = e3·D2 − e1·B = 0`, `D4 = D2·A − B² = 0`.
3. **The square.** §6 obtained a degree-12 polynomial as a *squared* factor in
   the gcd of two resultants of `numer(D4)` with its partials, and called the
   square "the exact algebraic signature of a double (touching) zero" without
   deriving it. That polynomial is simply **`Res_v(numer D2, numer B)`** —
   checked **coefficient by coefficient**, exact match for both classes:
   - 74883: `[9, 168, 942, 1078, −3704, −9952, 2912, 25376, 8000, −34560, −13568, 18432, 9216]`
   - 76900: `[27, 462, 2895, 8456, 12512, 5152, −6608, −1920, 13824, 2048, −18688, −6144, 4096]`

   The square is then no mystery: `D4 = D2·A − B²` vanishes on `{D2 = B = 0}`,
   and the critical-point elimination picks that variety up twice. Practically,
   §6 eliminated `v` from `numer(D4)` — a large dense bivariate polynomial;
   the same information is the resultant of `D2` (12 terms, degree 5) and `B`
   (18 terms).
4. **The CAD's critical slices.** The positive roots of `Res_v(D2,B)` are
   exactly `cad_exact.py`'s critical s-values — `1.3541859816…, 1.4009308846…`
   for 74883 and `0.3460815924…, 0.8796152231…` for 76900, matching §6b's table.

Eigenvalues recovered at the common zero, agreeing with §6 to all printed
digits: `19.2895038, ±1.541752475 ± 2.682949179i` (74883) and
`36.67508809, ±1.732903957 ± 1.832646799i` (76900).

### 3c. A classification, and one class closed outright

Since `B² ≥ 0`, `D4 = D2·A − B² > 0` forces `D2` and `A` to share a sign, and
Hurwitz needs `D2 > 0` anyway:

> **Stability requires `D2 > 0` and `A > 0`**, i.e. `e1e2 > e3` and `e3e4 > e2e5`
> — two sign conditions on products of the `e_k`, with no Hurwitz determinant
> above order 2.

And a class is degenerate exactly when `{D2=0}` meets `{B=0}` inside the open
quadrant. Run over all 13 stragglers this **predicts 74883 and 76900 and
nothing else** — the identity says in advance which classes will resist
certification, rather than discovering it afterwards.

> **New: class 76966 closes in one line.** `numer(A)` has all 24 coefficients
> nonpositive, so `A < 0` on the whole legal region; then either `D2 ≤ 0`
> (fatal) or `D2 > 0` and `D4 = D2·A − B² < 0` (fatal). This replaces its
> stage-F Sturm argument with a single coefficient-sign check.

### 3d. What it does not do, and a trap it caught

For **74883 and 76900 the necessary condition is not violated.** Exact rational
witnesses with both `D2 > 0` and `A > 0` exist:

| code | witness | D4 there |
|---|---|---|
| 74883 | `s = 11240696/9103929`, `v = 122887649/9994292` | `< 0`, consistent |
| 76900 | `s = 2321648/2714729`, `v = 883365005/9929128` | `< 0`, consistent |

At those points `B²` still dominates `D2·A`, which is a genuinely
two-dimensional inequality — so the full-quadrant claim for these two still
rests on `cad_exact.py`. **The prediction that no stronger lemma can kill the
two zero-margin cases survives this attempt too.**

> **Trap, worth recording.** A 41×41 decade grid in 50-digit arithmetic reports
> `0/1681` points with both `D2 > 0` and `A > 0` for 74883 and 76900 — i.e. it
> claims both classes close by the necessary condition. That is **wrong**: the
> region where both are positive is thin and falls between decades. Only exact
> rational sampling, one point per cell of the critical-slice decomposition,
> finds it. This is the same shape as the project's existing trap 2 — a
> coverage gap disguised as a filter — and it would have produced a confident
> false theorem.

---

## Where this leaves the proof

```
          before                              after
A  permittedness (Lemma A/C)   707    |  unchanged                        707
B  e2: L >= 10                 285    |  e2 + sharp e3 + e4, all closed   
C  Lemma B (spectral)          154    |  form in 12 statistics;
D  141 machine certificates     13    |  Lemma B unchanged                 13
E/F/G the 13 stragglers          0    |  76966 now closes in one line       0
```

Net change to the count: **none**, except 76966's certificate. Net change to
the character of the argument: Stage D stops being machine output and becomes a
theorem; the degeneracy of 74883/76900 stops being an observation and becomes a
consequence of `D4 = D2·A − B²`; and the density route now has a proved ceiling
at `n/2`.

### What I would try next

1. **The admissibility question is the real bottleneck** (§2c). The survivors
   all have short nonedge cycles whose eigenvectors are *inadmissible* — they
   leave the Krylov complement. A combinatorial characterisation of when a
   nonedge cycle's eigenvector lies in `W` would convert Lemma B's per-class
   linear algebra into an inspection, and that is the only remaining stage that
   plausibly becomes readable.
2. **Not `e6`, and not larger `n` by density.** The saturation at `C(n,2)/(n−1)`
   settles it: the `e_k` family cannot reach Geneson-like graphs. Chase the
   triangle/`Δ` side conditions instead, as §3b already concluded.
3. **`A > 0` as a screen at n=6.** The necessary condition `D2 > 0 ∧ A > 0` is
   cheap, size-independent in form, and closed one class here. Worth measuring
   its reach on n=6 before anything else — if it is strong there, it is a better
   general tool than another `e_k`.
