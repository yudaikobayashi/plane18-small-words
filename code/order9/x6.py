# Case x=6 of the f=13 type-B local model: T_1 rows = 3*perm on M_1, B (6x6 0/1, row/col sums 3) on M_2.
# Gram of t: t_a.t_b = -2|B_a & B_b| (a!=b), |t_a|^2=12, t in {+-1}^12, columns balanced.
import itertools
from functools import lru_cache
rows=[r for r in itertools.product((0,1),repeat=6) if sum(r)==3]
Bs=set()
def canon(B):
    best=None
    for p in itertools.permutations(range(6)):
        M=tuple(sorted(tuple(r[i] for i in p) for r in B))
        if best is None or M<best: best=M
    return best
def rec(ch,cs):
    if len(ch)==6:
        if all(c==3 for c in cs): Bs.add(canon(ch))
        return
    for r in rows:
        if ch and r<ch[-1]: continue
        ns=[a+b for a,b in zip(cs,r)]
        if max(ns)<=3: rec(ch+[r],ns)
rec([],[0]*6)
print('B classes',len(Bs))
bal=[c for c in itertools.product((1,-1),repeat=6) if sum(c)==0 and c[0]==1]
outer=[tuple(c[i]*c[j] for i in range(6) for j in range(i+1,6)) for c in bal]
@lru_cache(maxsize=None)
def real(t,k,s):
    if k==0: return all(v==0 for v in t)
    for i in range(s,len(outer)):
        nt=tuple(a-b for a,b in zip(t,outer[i]))
        if all(abs(v)<=6*(k-1) for v in nt) and real(nt,k-1,i): return True
    return False
for B in sorted(Bs):
    tg=tuple(-2*sum(x*y for x,y in zip(B[i],B[j])) for i in range(6) for j in range(i+1,6))
    print(B, 'realizable' if real(tg,12,0) else 'NOT realizable')
