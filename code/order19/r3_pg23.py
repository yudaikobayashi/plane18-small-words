# Independent check: no 17x17 orbit matrix K (order-19 collineation) with rank_3 K = 3.
# K entries 0..4, row/col sums 18, KK^T = K^TK = 18(I+J).
# Rank 3: K mod 3 = X Phi, rows x_i in F3^3, columns phi_j in (F3^3)^*.
# Projectively: N (row multiplicities on 13 points), M (column mult. on 13 lines).
# Necessary: sum M psi psi^T = 0, sum N x x^T = 0 (rows/cols totally isotropic, full rank),
#  row weight in {9,12} <=> sum_{psi through x} M = 8 or 5; same for columns.
# Then signs, residue types (w,n2) in allowed list, and pairwise bound
#  sum_t minprod(r_it, r_kt) <= 18 (i != k), minprod(1,1)=1,(1,2)=2,(2,2)=4,(0,*)=0.
import itertools, sys
import numpy as np
F=3
pts=[]
for v in itertools.product(range(3),repeat=3):
    if any(v):
        f=[c for c in v if c][0]
        if f==1: pts.append(v)
lines=pts[:]  # functionals, same reps
P=len(pts)
ev=np.array([[sum(a*b for a,b in zip(l,p))%3 for p in pts] for l in lines])  # ev[l][p]
inc=(ev==0)
def sym(v): return np.array([v[0]*v[0],v[1]*v[1],v[2]*v[2],v[0]*v[1],v[0]*v[2],v[1]*v[2]])%3
S=np.array([sym(p) for p in pts])  # 13x6
# PGL(3,3) as permutations of points with induced line perms
mats=[]
for m in itertools.product(range(3),repeat=9):
    A=np.array(m).reshape(3,3)
    if round(np.linalg.det(A))%3: mats.append(A)
pidx={p:i for i,p in enumerate(pts)}
def norm(v):
    v=tuple(int(c)%3 for c in v); f=[c for c in v if c][0]
    return tuple((c*f)%3 for c in v)  # f^-1 = f mod 3
pperm=[];seen=set()
for A in mats:
    pp=tuple(pidx[norm(A@np.array(p))] for p in pts)
    if pp not in seen: seen.add(pp); pperm.append(pp)
pperm=np.array(pperm); print('group',len(pperm))
# line perm induced: line l (set of points) -> image set
lineset=[frozenset(np.nonzero(inc[l])[0]) for l in range(P)]
lidx={s:i for i,s in enumerate(lineset)}
lperm=np.array([[lidx[frozenset(pp[list(s)])] for s in lineset] for pp in pperm])
def comps(n,k):
    if k==1: yield (n,); return
    for a in range(n+1):
        for r in comps(n-a,k-1): yield (a,)+r
def collinear(supp):
    return any(set(supp)<=lineset[l] for l in range(P))
# enumerate N with sum N x x^T = 0
cands=[]
for N in comps(17,P):
    Na=np.array(N)
    if (Na@S%3).any(): continue
    supp=list(np.nonzero(Na)[0])
    if collinear(supp): continue
    cands.append(Na)
print('N cands',len(cands))
reps={}
for Na in cands:
    key=tuple(max(tuple(Na[pp]) for pp in pperm))
    reps.setdefault(key,Na)
print('N orbits',len(reps))
SL=np.array([sym(l) for l in lines])
out=[]
for key,Na in reps.items():
    lsum=inc.astype(int)@Na   # per line
    A=[l for l in range(P) if lsum[l] in (5,8)]
    if not A: continue
    for Mpart in comps(17,len(A)):
        M=np.zeros(P,int); M[A]=Mpart
        if (M@SL%3).any(): continue
        if collinear([l for l in range(P) if M[l]]) : pass
        # columns span: lines in supp not concurrent
        suppM=[l for l in range(P) if M[l]]
        if any(all(inc[l][p] for l in suppM) for p in range(P)): continue
        psum=inc.T.astype(int)@M
        if any(Na[p] and psum[p] not in (5,8) for p in range(P)): continue
        out.append((Na.copy(),M.copy()))
print('(N,M) pairs',len(out))
np.save(sys.argv[1] if len(sys.argv)>1 else 'pairs.npy',np.array([np.concatenate([a,b]) for a,b in out]))
