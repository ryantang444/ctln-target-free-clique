"""
For the 5 holdout classes: determine the EXACT permitted set
   P(N) = { beta > 2 : (I+beta N)^{-1} 1 > 0 entrywise }
via Cramer's rule, with exact rational/algebraic arithmetic and Sturm-based
real root isolation (so no root can be missed).
"""
import numpy as np, sympy as sp

n = 5
pairs = [(a, b) for a in range(n) for b in range(n) if a != b]
b = sp.Symbol('b', real=True)

def Nmat(code):
    N = sp.zeros(n, n)
    for k, (i, j) in enumerate(pairs):
        if (code >> k) & 1:
            N[i, j] = 1
    return N

for code in [int(c) for c in np.load('h5_holdout.npy')]:
    N = Nmat(code)
    M = sp.eye(n) + b * N
    x = sp.simplify(M.inv() * sp.ones(n, 1))
    det = sp.factor(sp.expand(M.det()))
    print(f"\n================ code {code} ================")
    print("det(I+bN) =", det)
    print("x = (I+bN)^-1 1 =")
    for i in range(n):
        print(f"   x_{i} = {sp.factor(sp.simplify(x[i]))}")
    # exact permitted set: intersect {x_i>0} over i, on b>2
    sols = sp.solve([sp.Gt(sp.simplify(x[i]), 0) for i in range(n)] + [sp.Gt(b, 2)], b)
    print("PERMITTED SET on b>2 :", sols)
