# Relaxation of the x6=4 concurrent case (LOG 29): Latin square L of order n=3m, R=C=X={0..m-1},
# L(RxC) avoids X, and D (defined from L) is tiled by m disjoint transversals of L.  UNSAT => case impossible.
import sys, time
from pysat.formula import CNF, IDPool
from pysat.card import CardEnc, EncType
from pysat.solvers import Solver
m=int(sys.argv[1]); n=3*m; solver=sys.argv[2] if len(sys.argv)>2 else 'cadical153'
P=IDPool(); cnf=CNF()
l=lambda r,c,s:P.id(('l',r,c,s)); t=lambda r,c,k:P.id(('t',r,c,k)); z=lambda r,c,k,s:P.id(('z',r,c,k,s))
inX=lambda r,c:P.id(('x',r,c)); d=lambda r,c:P.id(('d',r,c))
def EO(lits): 
    for cl in CardEnc.equals(lits,1,vpool=P,encoding=EncType.seqcounter).clauses: cnf.append(cl)
for r in range(n):
    for c in range(n): EO([l(r,c,s) for s in range(n)])
    for s in range(n): EO([l(r,c,s) for c in range(n)]); EO([l(c,r,s) for c in range(n)])
for r in range(n):
    for c in range(n):
        x=inX(r,c); cnf.append([-x]+[l(r,c,s) for s in range(m)])
        for s in range(m): cnf.append([x,-l(r,c,s)])
        R=r<m; C=c<m; D=d(r,c)
        if R and C:
            cnf.append([-D]); cnf.append([-x])
        elif R or C:  # D = not x
            cnf.append([D,x]); cnf.append([-D,-x])
        else:
            cnf.append([-D,x]); cnf.append([D,-x])
        # D cell in exactly one transversal, non-D in none
        for k in range(m): cnf.append([D,-t(r,c,k)])
        lits=[t(r,c,k) for k in range(m)]
        for cl in CardEnc.atmost(lits,1,vpool=P,encoding=EncType.pairwise).clauses: cnf.append(cl)
        cnf.append([-D]+lits)
for k in range(m):
    for r in range(n): EO([t(r,c,k) for c in range(n)])
    for c in range(n): EO([t(r,c,k) for r in range(n)])
    for s in range(n):
        lits=[]
        for r in range(n):
            for c in range(n):
                v=z(r,c,k,s); lits.append(v)
                cnf.append([-v,t(r,c,k)]); cnf.append([-v,l(r,c,s)]); cnf.append([v,-t(r,c,k),-l(r,c,s)])
        EO(lits)
# symmetry: row 0 is in R; its D cells are in C^c; transversal k takes the k-th D cell of row 0 (by column) -- encode: t(0,c,k) -> no t(0,c',k') with c'<c, k'>k
for c in range(n):
    for k in range(m):
        for c2 in range(c):
            for k2 in range(k+1,m): cnf.append([-t(0,c,k),-t(0,c2,k2)])
# L row 0: symbols in C^c ... fix L(0,c) order partly: L(0,0..m-1) increasing among non-X (relabel non-X symbols)
for c in range(m):
    cnf.append([l(0,c,m+c)])
print('m',m,'n',n,'vars',P.top,'clauses',len(cnf.clauses),flush=True)
t0=time.time()
with Solver(name=solver,bootstrap_with=cnf.clauses) as S:
    import random
    rng=random.Random(sys.argv[3] if len(sys.argv)>3 else 0)
    for att in range(50):
        ass=[l(rng.randrange(m,n),rng.randrange(m,n),rng.randrange(n)) for _ in range(int(sys.argv[5]) if len(sys.argv)>5 else 4)]
        ok=S.solve(assumptions=ass)
        if ok: break
    print('SAT' if ok else 'UNSAT', round(time.time()-t0,1),'s',flush=True)
    if ok:
        mod=set(v for v in S.get_model() if v>0)
        out=open(sys.argv[4] if len(sys.argv)>4 else "L_out.txt","w")
        for r in range(n): out.write(" ".join(str(next(s for s in range(n) if l(r,c,s) in mod)) for c in range(n))+chr(10))
        out.close()
        for r in range(n): print(' '.join('%2d'%next(s for s in range(n) if l(r,c,s) in mod) for c in range(n)))
