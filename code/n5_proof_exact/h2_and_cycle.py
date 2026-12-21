"""
Two pieces of CLOSED-FORM (not grid-search) proof for n=5, both following
directly from exact arguments already present in Geneson's six-neuron
paper, applied/recognized correctly.

PART A: h=2 is combinatorially impossible.
Recall (eq. 27 derivation, six-neuron paper): stability REQUIRES L >= h+1,
where L = total number of 1's in N restricted to the "nonisolated" index
set H (|H|=h), and L is capped above by h(h-1) (the max possible number of
off-diagonal 1's in an h x h zero-diagonal 0/1 matrix). For h=2:
required L >= 3, but max possible L = 2*1 = 2. Contradiction. So h=2 is
IMPOSSIBLE for ANY legal (beta,t) -- not a grid result, a two-line count.

PART B: a pure cyclic "L=h" pattern is EXACTLY (all t, not just large t)
unstable. This is already proven in the six-neuron paper's own derivation
of (27) -- it is not stated there as a standalone fact because the paper
only needs it as a lemma en route to a DIFFERENT (weaker, asymptotic-style)
bound, but the argument itself is already a complete, finite-t, exact
eigenvalue computation. We verify it here directly for h=3 (a literal
3-cycle, which is exactly the extremal case found by the n=5 exhaustive
search) to confirm the margin equals 1-beta/2 EXACTLY, for every t, with
no limit involved.
"""
import sympy as sp

beta, t = sp.symbols('beta t', positive=True)

print("=== PART A: h=2 impossibility ===")
print("Required: L >= h+1 = 3.  Max possible L for h=2 (2 off-diagonal slots,")
print("each capped at 1): L_max = 2.  Since 3 > 2, h=2 is impossible for ANY")
print("legal (beta,t), for ANY ambient graph size m >= 2.  QED (no computation needed).")

print("\n=== PART B: exact 3-cycle (L=h=3) instability, for ALL t ===")
# Embed a pure 3-cycle in N on indices {0,1,2} (0-indexed), with indices
# 3,4 as "hub" vertices (isolated in N: all-zero row and column).
n = 5
N = sp.zeros(n, n)
N[0, 1] = 1
N[1, 2] = 1
N[2, 0] = 1
# indices 3,4: rows/cols stay zero (hub / isolated in N)

K = sp.eye(n) + beta * N + t * sp.ones(n, n)

# Geneson's exact eigenvector: a supported on the cycle {0,1,2},
# a_{i_s} = zeta^{-(s-1)}, zeta = exp(2*pi*i*1/3) (l=3, floor(l/2)=1).
# Use the algebraic (closed radical) form directly so sympy can verify the
# identity 1+zeta+zeta^2=0 by exact simplification rather than symbolic
# branch-cut manipulation of exp(2*pi*i/3)**(fractional power).
zeta = sp.Rational(-1, 2) + sp.sqrt(3) * sp.I / 2
zeta_inv = sp.together(sp.simplify(1 / zeta))
zeta_inv2 = sp.together(sp.simplify(zeta_inv**2))
a = sp.Matrix([[1, zeta_inv, zeta_inv2, 0, 0]])  # row vector, 1x5

lhs = sp.expand(a * K)
predicted = sp.expand((1 + beta * zeta) * a)
diff = sp.simplify(lhs - predicted)
print("a^T K           =", lhs)
print("(1+beta*zeta)*a =", predicted)
print("difference (should be exactly zero):", diff)
assert all(sp.simplify(d) == 0 for d in diff), "eigenvector identity failed to verify exactly"

print("\nzeta =", zeta, "=", sp.nsimplify(zeta), " Re(zeta) =", sp.re(zeta))
print("=> a^T is EXACTLY a left eigenvector of K, for every t, with eigenvalue")
print("   1 + beta*zeta, whose real part is exactly 1 - beta/2.")
print("Since legality requires beta > 2 strictly, this eigenvalue's real part")
print("is < 0 for EVERY t > 0 -- this graph is unstable at EVERY legal (beta,t),")
print("not just asymptotically. This matches the numerically-found margin of")
print("exactly -0.01 at beta=2.02 (1 - 2.02/2 = -0.01) EXACTLY, and now we know")
print("WHY: it is an exact eigenvalue identity, not a large-t approximation.")
