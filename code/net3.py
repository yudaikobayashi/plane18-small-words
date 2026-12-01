# 3-net analogue: Latin square L of order n=2m, R=C=X={0..m-1}, [r in R]+[c in C]+[L in X] in {0,2}.
import sys
from pysat.formula import CNF, IDPool
from pysat.card import CardEnc, EncType
from pysat.solvers import Solver
m=int(sys.argv[1]); n=2*m
P=IDPool(); cnf=CNF(); l=lambda r,c,s:P.id((r,c,s))
def EO(lits):
    for cl in CardEnc.equals(lits,1,vpool=P,encoding=EncType.seqcounter).clauses: cnf.append(cl)
for r in range(n):
    for c in range(n): EO([l(r,c,s) for s in range(n)])
    for s in range(n): EO([l(r,c,s) for c in range(n)]); EO([l(c,r,s) for c in range(n)])
for r in range(n):
    for c in range(n):
        k=(r<m)+(c<m)
        for s in range(n):
            tot=k+(s<m)
            if tot not in (0,2): cnf.append([-l(r,c,s)])
with Solver(name='cadical153',bootstrap_with=cnf.clauses) as S:
    print('m',m,'n',n,'SAT' if S.solve() else 'UNSAT')
