"""
Rigorous 2D box certification on the remaining compact strip.

What is left for codes 74883, 76900 (and, independently, 70118) is to show
   f(s,v) = -D4num > 0   for s in [p,q] (compact)  and  v > 0.
The s-direction Mobius trick cannot help here because the obstruction is a
NEGATIVE v^2 / v^3 coefficient: no reparameterisation of s turns a_2(s) < 0
into something positive.  So subdivide in both variables.

Split v > 0 into v in (0,1] and v in [1,inf); on the latter put v = 1/w,
w in (0,1], and multiply by w^{deg_v} (positive).  Both pieces are then
polynomial positivity on a COMPACT box [p,q] x [0,1].

On a box [s1,s2] x [v1,v2] with 0 <= s1, 0 <= v1, every monomial s^i v^j is
nondecreasing in both variables, so

   f  >=  sum_{c_ij > 0} c_ij s1^i v1^j  +  sum_{c_ij < 0} c_ij s2^i v2^j  =: LB

is a rigorous lower bound.  If LB > 0 the box is certified; otherwise split
the box in half along its longer side and recurse.  Exact rational
arithmetic throughout; termination is guaranteed because f is continuous and
strictly positive on the compact box.
"""
from fractions import Fraction as Fr
import sympy as sp

def lower_bound(f, s1, s2, v1, v2):
    tot = Fr(0)
    for (i, j), c in f.items():
        tot += c * (s1**i * v1**j if c > 0 else s2**i * v2**j)
    return tot

def certify_box(f, s1, s2, v1, v2, depth=0, maxdepth=40, stats=None):
    if stats is None:
        stats = {'boxes': 0, 'maxdepth': 0}
    stats['boxes'] += 1
    stats['maxdepth'] = max(stats['maxdepth'], depth)
    if lower_bound(f, s1, s2, v1, v2) > 0:
        return True, stats
    if depth >= maxdepth:
        return False, stats
    if (s2 - s1) >= (v2 - v1):
        m = (s1 + s2) / 2
        a, _ = certify_box(f, s1, m, v1, v2, depth + 1, maxdepth, stats)
        if not a:
            return False, stats
        return certify_box(f, m, s2, v1, v2, depth + 1, maxdepth, stats)
    m = (v1 + v2) / 2
    a, _ = certify_box(f, s1, s2, v1, m, depth + 1, maxdepth, stats)
    if not a:
        return False, stats
    return certify_box(f, s1, s2, m, v2, depth + 1, maxdepth, stats)

def flip_v(f, dv):
    """v -> 1/w, times w^dv : coefficient (i,j) -> (i, dv-j)"""
    out = {}
    for (i, j), c in f.items():
        out[(i, dv - j)] = out.get((i, dv - j), 0) + c
    return {m: c for m, c in out.items() if c}
