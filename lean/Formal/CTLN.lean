/-
# Formal verification of the lemmas derived in `code/n5_h5/DEENUM.md`

Machine-checked counterparts of the *reasoning* steps found on 2026-12-14.
Everything here is proved from scratch; there are no `sorry`s and no axioms
beyond Mathlib's.

WHAT IS AND IS NOT VERIFIED HERE.  The results of `DEENUM.md` come in two
kinds:

  (a) ALGEBRAIC/ORDER-THEORETIC CLAIMS -- the Hurwitz identities, the
      even/odd (Hermite-Biehler) decomposition, the sign-condition
      implications, the binomial identity behind the density threshold.
      These are the logical content, and they are what this file verifies.

  (b) THE CLOSED FORMS FOR e_k AS FUNCTIONS OF THE GRAPH -- e.g.
      `e4 = C(n,4) - C(n-2,2)P b^2 + ...`.  These are identities between a
      5x5 symbolic determinant and a motif expansion.  They are NOT verified
      here: they were checked in `code/n5_h5/closed_forms.py` against true principal
      minors for generic N at n = 4,5,6,7.  Formalising them would mean
      developing the motif expansion of `Matrix.det (1 + b * N)` inside Lean,
      which is a much larger project.  Do not read this file as certifying
      them.

So: the DERIVATIONS are machine-checked; the EXPANSIONS are still Python +
sympy.  That is the honest boundary.
-/
import Mathlib.Tactic
import Mathlib.Data.Nat.Choose.Basic

namespace CTLN

/-! ## 1. The Hurwitz determinants of a quintic

`K` is stable (every eigenvalue in the open right half-plane) iff
`p(w) = w^5 + e1 w^4 + e2 w^3 + e3 w^2 + e4 w + e5` is Hurwitz.  `D2`, `D3`,
`D4` are the leading principal minors of the Hurwitz matrix of `p`. -/

section Hurwitz

variable {R : Type*} [CommRing R] (e1 e2 e3 e4 e5 : R)

/-- The 2x2 Hurwitz determinant. -/
def D2 : R := e1 * e2 - e3

/-- The 3x3 Hurwitz determinant, as the determinant of the Hurwitz matrix. -/
def D3 : R := e1 * (e2 * e3 - e1 * e4) - (e3 * e3 - e1 * e5)

/-- The 4x4 Hurwitz determinant, expanded. -/
def D4 : R :=
  e1 * e2 * e3 * e4 - e1 * e1 * e4 * e4 - e3 * e3 * e4
    + 2 * e1 * e4 * e5 - e1 * e2 * e2 * e5 + e2 * e3 * e5 - e5 * e5

/-- `A = e3 e4 - e2 e5`. -/
def A : R := e3 * e4 - e2 * e5

/-- `B = e1 e4 - e5`. -/
def B : R := e1 * e4 - e5

/-- **The first identity**: `D3 = e3 * D2 - e1 * B`. -/
theorem D3_eq : D3 e1 e2 e3 e4 e5 = e3 * D2 e1 e2 e3 - e1 * B e1 e4 e5 := by
  unfold D3 D2 B; ring

/-- **The second identity**, the one that carries Direction 3:
`D4 = D2 * A - B^2`. -/
theorem D4_eq :
    D4 e1 e2 e3 e4 e5 = D2 e1 e2 e3 * A e2 e3 e4 e5 - (B e1 e4 e5) ^ 2 := by
  unfold D4 D2 A B; ring

/-! ### The even/odd (Hermite-Biehler) decomposition

Write `p(w) = h(w^2) + w * g(w^2)` with `h z = e1 z^2 + e3 z + e5` and
`g z = z^2 + e2 z + e4`.  Both are quadratics in `z = w^2`. -/

/-- The even part of `p`, as a polynomial in `z = w^2`. -/
def h (z : R) : R := e1 * z ^ 2 + e3 * z + e5

/-- The odd part of `p` divided by `w`, as a polynomial in `z = w^2`. -/
def g (z : R) : R := z ^ 2 + e2 * z + e4

/-- The stability polynomial. -/
def p (w : R) : R := w ^ 5 + e1 * w ^ 4 + e2 * w ^ 3 + e3 * w ^ 2 + e4 * w + e5

/-- The decomposition `p(w) = h(w^2) + w * g(w^2)` holds identically. -/
theorem p_eq_even_add_odd (w : R) :
    p e1 e2 e3 e4 e5 w = h e1 e3 e5 (w ^ 2) + w * g e2 e4 (w ^ 2) := by
  unfold p h g; ring

/-- `D4` is minus the resultant of the two quadratics `h` and `g`.  The
resultant of `a₂z²+a₁z+a₀` and `b₂z²+b₁z+b₀` is
`(a₂b₀-a₀b₂)² - (a₂b₁-a₁b₂)(a₁b₀-a₀b₁)`; here that is `B^2 - D2 * A`. -/
theorem D4_eq_neg_resultant :
    D4 e1 e2 e3 e4 e5
      = -(((e1 * e4 - e5 * 1) ^ 2)
          - (e1 * e2 - e3 * 1) * (e3 * e4 - e5 * e2)) := by
  unfold D4; ring

/-- **Proportionality of the even and odd parts.**  `h = e1 • g` as
polynomials exactly when `D2 = 0` and `B = 0`. -/
theorem h_eq_smul_g_iff :
    (∀ z : R, h e1 e3 e5 z = e1 * g e2 e4 z) ↔
      (D2 e1 e2 e3 = 0 ∧ B e1 e4 e5 = 0) := by
  constructor
  · intro hz
    have h0 := hz 0
    have h1 := hz 1
    have hm1 := hz (-1)
    unfold h g at h0 h1
    unfold D2 B
    -- h0 gives `e5 = e1 e4`; h1 minus h0 then gives `e3 = e1 e2`
    exact ⟨by linear_combination h0 - h1, by linear_combination -h0⟩
  · rintro ⟨hD2, hB⟩ z
    unfold D2 at hD2
    unfold B at hB
    have he3 : e3 = e1 * e2 := by linear_combination -hD2
    have he5 : e5 = e1 * e4 := by linear_combination -hB
    unfold h g
    rw [he3, he5]; ring

/-- **The factorisation at the degenerate point.**  When `D2 = 0` and `B = 0`,
the stability polynomial factors as a real root times an *even* quartic. -/
theorem p_factors (hD2 : D2 e1 e2 e3 = 0) (hB : B e1 e4 e5 = 0) (w : R) :
    p e1 e2 e3 e4 e5 w = (w + e1) * (w ^ 4 + e2 * w ^ 2 + e4) := by
  unfold D2 at hD2
  unfold B at hB
  have he3 : e3 = e1 * e2 := by linear_combination -hD2
  have he5 : e5 = e1 * e4 := by linear_combination -hB
  unfold p
  rw [he3, he5]; ring

/-- An even quartic has its roots in `±` pairs.  Together with `p_factors`
this is why the degenerate point is not a stable point: two of the four
quartet roots necessarily have non-positive real part. -/
theorem even_quartic_neg_root (w : R)
    (hw : w ^ 4 + e2 * w ^ 2 + e4 = 0) :
    (-w) ^ 4 + e2 * (-w) ^ 2 + e4 = 0 := by
  linear_combination hw

/-- Consequently all three Hurwitz determinants vanish simultaneously at a
common zero of `D2` and `B` -- the coincidence recorded in `RESULTS.md` sec.6
is forced, not accidental. -/
theorem hurwitz_all_vanish (hD2 : D2 e1 e2 e3 = 0) (hB : B e1 e4 e5 = 0) :
    D2 e1 e2 e3 = 0 ∧ D3 e1 e2 e3 e4 e5 = 0 ∧ D4 e1 e2 e3 e4 e5 = 0 := by
  refine ⟨hD2, ?_, ?_⟩
  · rw [D3_eq, hD2, hB]; ring
  · rw [D4_eq, hD2, hB]; ring

end Hurwitz

/-! ## 2. The necessary condition `D2 > 0 ∧ A > 0`

Since `B^2 ≥ 0`, `D4 = D2 * A - B^2 > 0` forces `D2` and `A` to share a sign.
Hurwitz already requires `D2 > 0`, so stability requires `A > 0` as well.
This is what closes class 76966 in one line. -/

section Sign

variable {K : Type*} [Field K] [LinearOrder K] [IsStrictOrderedRing K]
  (e1 e2 e3 e4 e5 : K)

/-- **Stability requires `A > 0`.** -/
theorem A_pos_of_stable (hD2 : 0 < D2 e1 e2 e3) (hD4 : 0 < D4 e1 e2 e3 e4 e5) :
    0 < A e2 e3 e4 e5 := by
  have hid : D4 e1 e2 e3 e4 e5
      = D2 e1 e2 e3 * A e2 e3 e4 e5 - (B e1 e4 e5) ^ 2 := D4_eq e1 e2 e3 e4 e5
  have hsq : (0:K) ≤ (B e1 e4 e5) ^ 2 := sq_nonneg _
  have hmul : 0 < D2 e1 e2 e3 * A e2 e3 e4 e5 := by linarith [hid ▸ hD4]
  by_contra hA
  rw [not_lt] at hA
  nlinarith [hmul, hD2, hA]

/-- **The 76966 closure principle.**  If `A ≤ 0` everywhere on the legal
region then the graph is never stable: either `D2 ≤ 0`, which already fails
the Hurwitz test, or `D2 > 0` and then `D4 < 0`, which fails it too. -/
theorem not_stable_of_A_nonpos (hA : A e2 e3 e4 e5 ≤ 0) :
    ¬ (0 < D2 e1 e2 e3 ∧ 0 < D4 e1 e2 e3 e4 e5) := by
  rintro ⟨hD2, hD4⟩
  exact absurd (A_pos_of_stable e1 e2 e3 e4 e5 hD2 hD4) (not_lt.mpr hA)

end Sign

/-! ## 3. The sharp `e3` corollary at `n = 5`

`RESULTS.md` sec.3b states the `e3` bound with a density hypothesis
`L ≥ C(n,2)/2`.  At `n = 5` that reads `L ≥ 5`, which Lemma C already supplies
for every *permitted* `h = 5` graph -- so the hypothesis is free and the
theorem becomes purely structural.

With `T = 0`, the coefficients of `s * e3` under `β = 2+s, t = (1+v)/s` are
(computed in `code/n5_h5/closed_forms.py`, sec.5):

    s³ : -3P              s²  : Δ - 12P
    s¹ : 10 - 3L - 12P + 4Δ   s⁰  : 30 - 6L + 4Δ
    vs² : Δ               vs¹ : -3L + 4Δ        vs⁰ : 30 - 6L + 4Δ

We verify that these force `s * e3 < 0` on the open quadrant. -/

section SharpE3

/-- `s * e3` at `n = 5` with `T = 0`, as a polynomial in `s, v` with
coefficients in the statistics `L, P, Δ`. -/
def e3sv {K : Type*} [Field K] [LinearOrder K] [IsStrictOrderedRing K]
    (L P Δ s v : K) : K :=
  (-3 * P) * s ^ 3 + (Δ - 12 * P) * s ^ 2
    + (10 - 3 * L - 12 * P + 4 * Δ) * s + (30 - 6 * L + 4 * Δ)
    + Δ * s ^ 2 * v + (-3 * L + 4 * Δ) * s * v + (30 - 6 * L + 4 * Δ) * v

/-- **The sharp `e3` corollary.**  For a permitted `h = 5` graph (so `L ≥ 5`
by Lemma C) with no directed nonedge triangle (`T = 0`) and `Δ ≤ 0`, the
quantity `s * e3` is strictly negative on the whole open legal region.  No
density hypothesis is needed. -/
theorem e3sv_neg {K : Type*} [Field K] [LinearOrder K] [IsStrictOrderedRing K]
    {L P Δ s v : K}
    (hL : 5 ≤ L) (hP : 0 ≤ P) (hΔ : Δ ≤ 0) (hs : 0 < s) (hv : 0 < v) :
    e3sv L P Δ s v < 0 := by
  have hs2 : (0:K) < s ^ 2 := by positivity
  have hs3 : (0:K) < s ^ 3 := by positivity
  have hsv : (0:K) < s * v := mul_pos hs hv
  have hs2v : (0:K) < s ^ 2 * v := mul_pos hs2 hv
  -- every monomial of `s * e3`, written as a non-negative product
  have a1 : (0:K) ≤ (3 * P) * s ^ 3 := mul_nonneg (by linarith) hs3.le
  have a2 : (0:K) ≤ (12 * P - Δ) * s ^ 2 := mul_nonneg (by linarith) hs2.le
  have a3 : (0:K) ≤ (3 * L + 12 * P - 4 * Δ - 10) * s :=
    mul_nonneg (by linarith) hs.le
  have a4 : 30 - 6 * L + 4 * Δ ≤ 0 := by linarith
  have a5 : (0:K) ≤ (-Δ) * (s ^ 2 * v) := mul_nonneg (by linarith) hs2v.le
  have a7 : (0:K) ≤ (6 * L - 4 * Δ - 30) * v := mul_nonneg (by linarith) hv.le
  -- the `s*v` coefficient is STRICTLY negative: -3L + 4Δ ≤ -15
  have a6 : (0:K) < (3 * L - 4 * Δ) * (s * v) := mul_pos (by linarith) hsv
  unfold e3sv
  linarith

end SharpE3

/-! ## 4. The density threshold `C(n,2)/(k-1)`

`code/n5_h5/closed_forms.py` sec.4 verifies `F_k(β) = k·C(n,k) - C(n-2,k-2)·L·β + O(β²)`.
The binding `s⁰` coefficient is `F_k(2)`, so with the other motif statistics
zero the criterion `F_k(2) ≤ 0` reads `L ≥ k·C(n,k) / (2·C(n-2,k-2))`.  The
closed form `C(n,2)/(k-1)` for that bound rests on the binomial identity
verified here. -/

section Threshold

/-- The key binomial identity, stated without truncated subtraction by writing
`n = m+2` and `k = j+2`:
`C(n,k) · k(k-1) = C(n-2,k-2) · n(n-1)`. -/
theorem choose_mul_identity (m j : ℕ) (hjm : j ≤ m) :
    Nat.choose (m + 2) (j + 2) * ((j + 2) * (j + 1))
      = Nat.choose m j * ((m + 2) * (m + 1)) := by
  -- `Nat.add_one_mul_choose_eq : (n+1) * C(n,k) = C(n+1,k+1) * (k+1)`
  have h1 : (j + 2) * Nat.choose (m + 2) (j + 2)
      = (m + 2) * Nat.choose (m + 1) (j + 1) := by
    have h := Nat.add_one_mul_choose_eq (m + 1) (j + 1)
    simp only [show m + 1 + 1 = m + 2 from rfl, show j + 1 + 1 = j + 2 from rfl] at h
    rw [Nat.mul_comm (j + 2)]
    exact h.symm
  have h2 : (j + 1) * Nat.choose (m + 1) (j + 1)
      = (m + 1) * Nat.choose m j := by
    rw [Nat.add_one_mul_choose_eq m j]
    exact Nat.mul_comm _ _
  have hne : Nat.choose (m + 1) (j + 1) ≠ 0 :=
    Nat.choose_ne_zero (by omega)
  -- multiply h1 by (j+1) and substitute h2, then cancel the common factor
  have key : Nat.choose (m + 2) (j + 2) * ((j + 2) * (j + 1))
      * Nat.choose (m + 1) (j + 1)
      = Nat.choose m j * ((m + 2) * (m + 1)) * Nat.choose (m + 1) (j + 1) := by
    calc Nat.choose (m + 2) (j + 2) * ((j + 2) * (j + 1))
            * Nat.choose (m + 1) (j + 1)
        = ((j + 2) * Nat.choose (m + 2) (j + 2))
            * ((j + 1) * Nat.choose (m + 1) (j + 1)) := by ring
      _ = ((m + 2) * Nat.choose (m + 1) (j + 1))
            * ((m + 1) * Nat.choose m j) := by rw [h1, h2]
      _ = Nat.choose m j * ((m + 2) * (m + 1))
            * Nat.choose (m + 1) (j + 1) := by ring
  exact Nat.eq_of_mul_eq_mul_right (Nat.pos_of_ne_zero hne) key

/-- **The threshold is exactly `C(n,2)/(k-1)`.**  With every motif statistic
other than `L` set to zero, the criterion `F_k(2) ≤ 0` reads
`L ≥ k·C(n,k) / (2·C(n-2,k-2))`.  Writing `n = m+2`, `k = j+2`, that bound
equals `n(n-1) / (2(k-1))`, i.e. `C(n,2)/(k-1)`. -/
theorem threshold_eq (m j : ℕ) (hjm : j ≤ m) :
    ((j + 2 : ℚ) * Nat.choose (m + 2) (j + 2)) / (2 * Nat.choose m j)
      = ((m + 2 : ℚ) * (m + 1)) / (2 * (j + 1)) := by
  have hmj : (Nat.choose m j : ℚ) ≠ 0 := by
    have : Nat.choose m j ≠ 0 := Nat.choose_ne_zero hjm
    exact_mod_cast this
  have key := choose_mul_identity m j hjm
  have keyQ : (Nat.choose (m + 2) (j + 2) : ℚ) * ((j + 2) * (j + 1))
      = (Nat.choose m j : ℚ) * ((m + 2) * (m + 1)) := by exact_mod_cast key
  rw [div_eq_div_iff (by positivity) (by positivity)]
  linear_combination 2 * keyQ

/-- Specialised to the cases tabulated in `DEENUM.md`: `e2 : C(n,2)`,
`e3 : C(n,2)/2`, `e4 : C(n,2)/3`, so `e_k : C(n,2)/(k-1)`. -/
example : ((2 + 2 : ℚ) * Nat.choose (3 + 2) (2 + 2)) / (2 * Nat.choose 3 2)
    = ((3 + 2 : ℚ) * (3 + 1)) / (2 * (2 + 1)) := threshold_eq 3 2 (by omega)

end Threshold

end CTLN
