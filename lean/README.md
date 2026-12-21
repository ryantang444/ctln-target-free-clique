# `lean/` — Lean 4 verification of the DEENUM lemmas

Machine-checked counterparts of the reasoning steps in
[`../code/n5_h5/DEENUM.md`](../code/n5_h5/DEENUM.md). Lean 4 (v4.37.0) + Mathlib.

```sh
cd lean
lake exe cache get     # prebuilt Mathlib oleans (~6 GB)
lake build             # 0 errors; prints the axiom audit
```

`Formal/CTLN.lean` holds the statements and proofs; `Formal/Audit.lean` runs
`#print axioms` on all 13 theorems. **All 13 depend only on Mathlib's three
standard axioms — `propext`, `Classical.choice`, `Quot.sound` — and no
`sorryAx` appears anywhere.**

## What is verified

| theorem | claim |
|---|---|
| `D3_eq` | `D3 = e3·D2 − e1·B` |
| `D4_eq` | **`D4 = D2·A − B²`** — the identity carrying Direction 3 |
| `D4_eq_neg_resultant` | `D4 = −Res_z(h, g)` for the two quadratics |
| `p_eq_even_add_odd` | `p(w) = h(w²) + w·g(w²)` (Hermite–Biehler split) |
| `h_eq_smul_g_iff` | `h = e1·g` ⟺ `D2 = 0 ∧ B = 0` |
| `p_factors` | at a common zero, `p(w) = (w+e1)(w⁴+e2w²+e4)` |
| `even_quartic_neg_root` | the quartic's roots come in `±` pairs |
| `hurwitz_all_vanish` | `D2 = D3 = D4 = 0` there, *forced* not coincidental |
| `A_pos_of_stable` | stability requires `A > 0` (since `B² ≥ 0`) |
| `not_stable_of_A_nonpos` | `A ≤ 0` ⟹ never stable — the 76966 closure |
| `e3sv_neg` | the sharp `e3` corollary: `L≥5, Δ≤0, P≥0, T=0, s,v>0 ⟹ s·e3 < 0` |
| `choose_mul_identity` | `C(n,k)·k(k−1) = C(n−2,k−2)·n(n−1)` |
| `threshold_eq` | the density threshold equals `C(n,2)/(k−1)` |

The `D2`/`D3`/`D4` definitions were cross-checked against the Hurwitz matrix
minors in sympy, so Lean is verifying claims about the same polynomials the
Python pipeline uses — not just internally consistent ones.

## What is NOT verified here

**The closed forms for `e_k` as functions of the graph** — e.g.
`e4 = C(n,4) − C(n−2,2)Pβ² + …`. Those are identities between a 5×5 symbolic
determinant and a motif expansion, and they remain checked only by
`../code/n5_h5/closed_forms.py` against true principal minors for generic `N` at
`n = 4,5,6,7`. Formalising them means building the motif expansion of
`Matrix.det (1 + β·N)` in Lean, which is a much larger project.

Also not verified: anything requiring real algebraic geometry over the
quadrant — the CAD/Sturm decision procedure for classes 74883 and 76900
(`cad_exact.py`) is untouched.

So the **derivations** are machine-checked; the **expansions** and the
**decision procedure** are still Python + sympy. Read the table above as the
exact boundary.
