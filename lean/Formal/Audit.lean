import Formal.CTLN

/-!
# Axiom audit

Every theorem in `Formal.CTLN` must depend only on Mathlib's three standard
axioms (`propext`, `Classical.choice`, `Quot.sound`).  If `sorryAx` ever
appears in this output, a proof is incomplete.

Build with `lake build` and read the `info:` lines.
-/

#print axioms CTLN.D3_eq
#print axioms CTLN.D4_eq
#print axioms CTLN.p_eq_even_add_odd
#print axioms CTLN.D4_eq_neg_resultant
#print axioms CTLN.h_eq_smul_g_iff
#print axioms CTLN.p_factors
#print axioms CTLN.even_quartic_neg_root
#print axioms CTLN.hurwitz_all_vanish
#print axioms CTLN.A_pos_of_stable
#print axioms CTLN.not_stable_of_A_nonpos
#print axioms CTLN.e3sv_neg
#print axioms CTLN.choose_mul_identity
#print axioms CTLN.threshold_eq
