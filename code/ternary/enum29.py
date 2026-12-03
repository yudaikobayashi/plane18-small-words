# Arithmetic part of the weight-29 proof, generic: line types (x,y) (x '+', y '-' points), x = y mod 3.
# Profiles at + points: 19 lines through P, each with x>=1, sum(x-1)=a-1, sum y=b.  At - points symmetric.
# Then solve for numbers of 'special' lines (types other than (1,1),(3,0),(0,3)) and point multiplicities.
import sys, itertools
from ortools.sat.python import cp_model
from collections import Counter
a,b=int(sys.argv[1]),int(sys.argv[2])
types=[(x,y) for x in range(a+1) for y in range(b+1) if x+y>=2 and (x-y)%3==0]
def profiles(sign):
    own,oth=(a,b) if sign>0 else (b,a)
    T=[(t[0],t[1]) if sign>0 else (t[1],t[0]) for t in types]  # (own,other) counts
    T=[t for t in T if t[0]>=1]
    T=sorted(set(T))
    res=[]
    def rec(i,left,so,sx,cur):
        if left==0:
            if so==own-1 and sx==oth: res.append(tuple(cur))
            return
        if i==len(T): return
        o,x=T[i]
        for k in range(left,-1,-1):
            if so+k*(o-1)>own-1 or sx+k*x>oth: continue
            rec(i+1,left-k,so+k*(o-1),sx+k*x,cur+[((o,x) if sign>0 else (x,o),k)]*(k>0))
    rec(0,19,0,0,[])
    return [tuple((t,k) for t,k in p) for p in res]
P=profiles(+1); M=profiles(-1)
print('+ profiles',len(P)); [print('  ',p) for p in P]
print('- profiles',len(M)); [print('  ',p) for p in M]
# CP-SAT: m_p, n_T, incidence balance per type; enumerate all solutions for special-type counts
base={(1,1),(3,0),(0,3)}
alltypes=sorted({t for p in P+M for t,k in p})
md=cp_model.CpModel()
mp=[md.NewIntVar(0,a,'') for _ in P]; mm=[md.NewIntVar(0,b,'') for _ in M]
md.Add(sum(mp)==a); md.Add(sum(mm)==b)
n={t:md.NewIntVar(0,400,str(t)) for t in alltypes}
for t in alltypes:
    x,y=t
    if x>0: md.Add(x*n[t]==sum(dict(p).get(t,0)*mp[i] for i,p in enumerate(P)))
    if y>0: md.Add(y*n[t]==sum(dict(p).get(t,0)*mm[i] for i,p in enumerate(M)))
md.Add(sum(n[t]*(t[0]*(t[0]-1)//2) for t in alltypes)==a*(a-1)//2)
md.Add(sum(n[t]*(t[1]*(t[1]-1)//2) for t in alltypes)==b*(b-1)//2)
md.Add(sum(n[t]*t[0]*t[1] for t in alltypes)==a*b)
spec=[t for t in alltypes if t not in base]
class CB(cp_model.CpSolverSolutionCallback):
    def __init__(s): super().__init__(); s.seen=set()
    def on_solution_callback(s):
        key=tuple((t,s.Value(n[t])) for t in spec if s.Value(n[t]))
        s.seen.add(key)
sv=cp_model.CpSolver(); sv.parameters.enumerate_all_solutions=True; sv.parameters.num_workers=1
cb=CB(); st=sv.Solve(md,cb)
print(sv.StatusName(st),'distinct special-line count vectors:',len(cb.seen))
for k in sorted(cb.seen): print('  ',k)
