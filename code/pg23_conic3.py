# PG(2,3): collineations of order 3 preserving the conic xz=y^2; count their fixed points (expect 1).
import itertools
F=3
pts=[]
for v in itertools.product(range(3),repeat=3):
    if any(v):
        # normalize: first nonzero =1
        i=next(j for j in range(3) if v[j]); 
        if v[i]==1: pts.append(v)
conic={p for p in pts if (p[0]*p[2]-p[1]*p[1])%3==0}
def norm(v):
    i=next(j for j in range(3) if v[j]); inv=1 if v[i]==1 else 2
    return tuple(x*inv%3 for x in v)
def app(A,v): return norm(tuple(sum(A[i][j]*v[j] for j in range(3))%3 for i in range(3)))
res={}
for e in itertools.product(range(3),repeat=9):
    A=[e[0:3],e[3:6],e[6:9]]
    det=(A[0][0]*(A[1][1]*A[2][2]-A[1][2]*A[2][1])-A[0][1]*(A[1][0]*A[2][2]-A[1][2]*A[2][0])+A[0][2]*(A[1][0]*A[2][1]-A[1][1]*A[2][0]))%3
    if det==0: continue
    if {app(A,p) for p in conic}!=conic: continue
    perm={p:app(A,p) for p in pts}
    if all(perm[p]==p for p in pts): continue
    if all(perm[perm[perm[p]]]==p for p in pts):
        f=sum(perm[p]==p for p in pts); fc=sum(perm[p]==p for p in conic)
        res[(f,fc)]=res.get((f,fc),0)+1
print('conic',len(conic),'order-3 elements (fixed pts, fixed conic pts): count',res)
