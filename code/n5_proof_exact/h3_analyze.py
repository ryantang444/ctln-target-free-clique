import sympy as sp
import pickle

beta, t, z = sp.symbols('beta t z', positive=True)

with open('h3_charpolys.pkl', 'rb') as f:
    data = pickle.load(f)

print(f"Analyzing {len(data)} isomorphism classes (h=3, L in {{4,5,6}})\n")

for canon, pattern, coeff_strs in data:
    coeffs = [sp.sympify(c) for c in coeff_strs]  # degree 5, leading coeff first
    full_poly = sum(c * z**(5 - i) for i, c in enumerate(coeffs))
    full_poly = sp.expand(full_poly)

    # factor out (z+1): divide
    quotient, remainder = sp.div(sp.Poly(full_poly, z), sp.Poly(z + 1, z))
    remainder_expr = sp.simplify(remainder.as_expr())
    L = sum(v for v in pattern.values())
    print(f"--- pattern L={L}, canon={canon} ---")
    print(f"  remainder after dividing by (z+1): {remainder_expr}  (should be 0)")

    quartic = sp.Poly(sp.expand(quotient.as_expr()), z)
    qcoeffs = quartic.all_coeffs()  # [1, a1, a2, a3, a4]
    qcoeffs = [sp.simplify(c) for c in qcoeffs]
    a1, a2, a3, a4 = qcoeffs[1], qcoeffs[2], qcoeffs[3], qcoeffs[4]
    print(f"  a1={a1}")
    print(f"  a2={a2}")
    print(f"  a3={a3}")
    print(f"  a4={a4}")

    H3 = sp.simplify(a1 * a2 * a3 - a3**2 - a1**2 * a4)
    print(f"  Routh-Hurwitz H3 = a1*a2*a3 - a3^2 - a1^2*a4 = {H3}")
    print()
