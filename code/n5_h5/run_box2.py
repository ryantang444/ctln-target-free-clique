import sympy as sp, time, sys
from fractions import Fraction as Fr
from certs import Kmat, ek_list, hurwitz_minors
from box_cert2 import translate_s, flip_v, cert
s, v = sp.symbols('s v', positive=True)
JOBS = [(74883, Fr(6,5), Fr(3,2)), (76900, Fr(4,5), Fr(1)), (70118, Fr(12), Fr(50))]
for code, p, q in JOBS:
    K = Kmat(code); e = ek_list(K)
    num, _ = sp.fraction(sp.cancel(sp.together(hurwitz_minors(e)[2])))
    f = sp.expand(-num); P = sp.Poly(f, s, v)
    fd = {m: Fr(int(c)) for m, c in zip(P.monoms(), P.coeffs())}
    ds, dv = P.degree(s), P.degree(v)
    g = translate_s(fd, p, ds)            # now sigma in [0, q-p]
    W = q - p
    print(f"\n================ code {code} ================ s in [{p},{q}]  "
          f"(sigma in [0,{W}])", flush=True)
    t0 = time.time()
    o1, s1 = cert(g, Fr(0), W, Fr(0), Fr(1))
    print(f"  v in [0,1]   : {'CERTIFIED' if o1 else 'FAILED'}  "
          f"({s1['n']} boxes, depth {s1['d']}, {time.time()-t0:.1f}s)", flush=True)
    t0 = time.time()
    o2, s2 = cert(flip_v(g, dv), Fr(0), W, Fr(0), Fr(1))
    print(f"  v in [1,inf) : {'CERTIFIED' if o2 else 'FAILED'}  "
          f"({s2['n']} boxes, depth {s2['d']}, {time.time()-t0:.1f}s)", flush=True)
    print(f"  ==> strip {'CLOSED' if o1 and o2 else 'STILL OPEN'}", flush=True)
