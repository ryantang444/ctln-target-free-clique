"""Stage A, strictly exact: rational isolating intervals, no floats, no rounding.
Usage: python3 permitted_exact_strict.py <dir containing reps.npy, perm_union.npy, ever_perm_exact.npy>
Result (2026-12-24): 705 ever-permitted classes, identical to permitted_exact.py;
the union file adds 71334 and 74922, which are provably never permitted."""
# Truly exact ever-permitted test: rational isolating intervals, no floats anywhere.
import sys, numpy as np, sympy as sp, pickle, time
from sympy import Poly, QQ, Rational as R
D = sys.argv[1]
n=5; pairs=[(a,c) for a in range(n) for c in range(n) if a!=c]
b=sp.Symbol('b')
def Nmat(code):
    N=[[0]*n for _ in range(n)]
    for k,(i,j) in enumerate(pairs):
        if (code>>k)&1: N[i][j]=1
    return N
def polys(code):
    N=Nmat(code)
    M=sp.Matrix(n,n,lambda i,j:(1 if i==j else 0)+b*N[i][j])
    out=[Poly(M.det(method='berkowitz'),b)]
    for i in range(n):
        Mi=M.copy()
        for r in range(n): Mi[r,i]=1
        out.append(Poly(Mi.det(method='berkowitz'),b))
    return out
def ever_permitted(code):
    ps=polys(code)
    P=Poly(1,b)
    for p in ps:
        if p.degree()>=1: P=P*p
    ivs=[]
    if P.degree()>=1:
        P=P.sqf_part()
        ivs=sorted((R(a),R(c)) for (a,c),_ in P.intervals(inf=2))
        ivs=[list(x) for x in ivs]
        for x in ivs:                      # push left endpoints strictly above 2
            while x[0]<=2 and not (x[0]==x[1]):
                a2,c2=P.refine_root(x[0],x[1],eps=(x[1]-x[0])/4); x[0],x[1]=R(a2),R(c2)
        ivs=[x for x in ivs if not (x[0]==x[1]==2)]
        ivs.sort()
        changed=True
        while changed:
            changed=False
            for k in range(len(ivs)-1):
                if ivs[k][1] >= ivs[k+1][0]:
                    for j in (k,k+1):
                        a,c=ivs[j]
                        if a!=c:
                            a2,c2=P.refine_root(a,c,eps=(c-a)/4)
                            ivs[j]=[R(a2),R(c2)]
                    changed=True
        for k in range(len(ivs)-1):
            assert ivs[k][1] < ivs[k+1][0], (code, ivs)   # strictly disjoint
    probes=[]; prev=R(2)
    for a,c in ivs:
        if a>prev: probes.append((prev+a)/2)
        prev=c
    probes.append(max(prev,R(2))+1)
    for pr in probes:
        assert pr>2 and P.eval(pr)!=0
        vals=[p.eval(pr) for p in ps]
        d=vals[0]
        if all(v!=0 and (v>0)==(d>0) for v in vals[1:]): return True, pr
    return False, None
reps=np.load(D+'/reps.npy')
res={}; t0=time.time()
for i,code in enumerate(reps):
    res[int(code)]=ever_permitted(int(code))
    if i%1000==0: print(i, time.time()-t0, sum(v[0] for v in res.values()), flush=True)
pickle.dump(res,open('perm_exact2.pkl','wb'))
ever=np.array([res[int(c)][0] for c in reps])
u=np.load(D+'/perm_union.npy'); e1=np.load(D+'/ever_perm_exact.npy')
print('exact2 ever-permitted:',ever.sum(),' old exact:',e1.sum(),' union file shape',u.shape,u.dtype,u.sum())
np.save('ever_perm_exact2.npy',ever)
