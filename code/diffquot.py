# Z19 hyperoval case: m_k(d) = #edges of difference d in factor k (17 factors, d=1..9).
# Necessary: row sums 9, column sums p-2, M^T M = (2*c_same + (p-2)) on diag, c_diff off-diag.
import sys
from pysat.formula import IDPool
from ortools.sat.python import cp_model
p=int(sys.argv[1]) if len(sys.argv)>1 else 19
h=(p-1)//2; K=p-2
# orbit counts: same difference d: (C(p,2)-p)/p ; different: (p*p-4p)/p
same=(p*(p-1)//2 - p)//p; diff=(p*p-4*p)//p
print('p',p,'factors',K,'diffs',h,'same',same,'diff',diff)
md=cp_model.CpModel()
m=[[md.NewIntVar(0,h,'m%d_%d'%(k,d)) for d in range(h)] for k in range(K)]
for k in range(K): md.Add(sum(m[k])==h)
for d in range(h): md.Add(sum(m[k][d] for k in range(K))==p-2)
sq=[[md.NewIntVar(0,h*h,'') for d in range(h)] for k in range(K)]
for k in range(K):
    for d in range(h): md.AddMultiplicationEquality(sq[k][d],[m[k][d],m[k][d]])
for d in range(h): md.Add(sum(sq[k][d] for k in range(K))==2*same+p-2)
for d in range(h):
    for e in range(d+1,h):
        pr=[md.NewIntVar(0,h*h,'') for k in range(K)]
        for k in range(K): md.AddMultiplicationEquality(pr[k],[m[k][d],m[k][e]])
        md.Add(sum(pr)==diff)
# starter factor (the fixed passant's orbit): all differences once
if len(sys.argv)>2 and sys.argv[2]=='starter':
    for d in range(h): md.Add(m[0][d]==1)
# symmetry: rows lex
s=cp_model.CpSolver(); s.parameters.max_time_in_seconds=float(sys.argv[3]) if len(sys.argv)>3 else 300; s.parameters.num_workers=6
r=s.Solve(md); print(s.StatusName(r))
if r in (cp_model.OPTIMAL,cp_model.FEASIBLE):
    for k in range(K): print([s.Value(m[k][d]) for d in range(h)])
