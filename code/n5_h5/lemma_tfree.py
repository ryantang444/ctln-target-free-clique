"""
Verify two structural lemmas symbolically (both are the engine for h=5).

LEMMA A (permittedness is t-free).  For K = C + t*J with C = I+beta*N:
    K^{-1} 1 = C^{-1} 1 / (1 + t * 1'C^{-1}1)
so if C^{-1}1 > 0 then 1'C^{-1}1 > 0 and K^{-1}1 > 0 for every t>0, and
conversely.  (Sherman-Morrison.)

LEMMA B (exact t-free eigenvalues -- the real content of the "cycle trick").
    If a'N = mu*a' and a'1 = 0, then a'K = (1+beta*mu) a'  for EVERY t.
Hence K has the exact eigenvalue 1+beta*mu at every t, and if
Re(mu) < -1/beta the graph is unstable at EVERY legal t.
Since beta>2, Re(mu) <= -1/2 is sufficient.

Corollary B': a'1 = 0 is automatic (for mu != 0) iff a is orthogonal to the
ROW-SUM vector N*1, because a'1 = (1/mu) a'(N 1).
"""
import sympy as sp

beta, t, mu = sp.symbols('beta t mu', positive=True)
n = 5

# --- Lemma A, symbolically on a generic symmetric-free C -------------------
Csym = sp.Matrix(n, n, lambda i, j: sp.Symbol(f'c{i}{j}'))
one = sp.ones(n, 1)
K = Csym + t * sp.ones(n, n)
lhs = sp.simplify(K.inv() * one)
s = (Csym.inv() * one)
scal = 1 + t * (one.T * Csym.inv() * one)[0, 0]
rhs = sp.simplify(s / scal)
print("LEMMA A: K^-1 1 == (C^-1 1)/(1+t*1'C^-1 1)?  ",
      sp.simplify(lhs - rhs) == sp.zeros(n, 1))

# --- Lemma B, symbolically with a generic N and generic left eigenvector ---
Ns = sp.Matrix(n, n, lambda i, j: 0 if i == j else sp.Symbol(f'N{i}{j}'))
a = sp.Matrix(1, n, lambda i, j: sp.Symbol(f'a{j}'))
K2 = sp.eye(n) + beta * Ns + t * sp.ones(n, n)
# impose a'N = mu a'  and  a'1 = 0 as side relations, then check a'K2
expr = sp.expand(a * K2 - (1 + beta * mu) * a)
# substitute a'N -> mu a'  and  sum(a) -> 0
aN = sp.expand(a * Ns)
subs_rel = {}
resid = []
for j in range(n):
    # expr_j = a_j + beta*(a'N)_j + t*sum(a) - (1+beta*mu) a_j
    #        = beta*((a'N)_j - mu*a_j) + t*sum(a)
    resid.append(sp.simplify(expr[j] - (beta * (aN[j] - mu * a[j]) + t * sum(a))))
print("LEMMA B: a'K - (1+beta*mu)a' == beta*(a'N - mu a') + t*(sum a)?  ",
      all(r == 0 for r in resid))
print("   => if a'N = mu a' and sum(a)=0, then a'K = (1+beta*mu)a' identically in t.")

# --- the 3-cycle is just the l=3 instance of Lemma B ----------------------
zeta = sp.Rational(-1, 2) + sp.sqrt(3) * sp.I / 2
print("\n3-cycle check: zeta^0+zeta^-1+zeta^-2 =",
      sp.simplify(1 + 1/zeta + 1/zeta**2), " (so sum(a)=0 automatically)")
print("Re(1+beta*zeta) = 1 - beta/2  -> negative for all beta>2, every t.")
