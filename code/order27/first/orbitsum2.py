# Check: Level-2 row-0 reps (reps2.txt) partition all admissible rows under the symmetry group.
import numpy as np
from math import factorial
from collections import Counter
M=np.arange(6**9); V=np.stack([(M//6**u)%6 for u in range(9)],axis=1)
ok=np.ones(len(V),bool)
for R in range(6):
    for c in range(3):
        ok&=((V[:,c::3]==R).sum(1)<=2)
A=np.stack([(V==np.roll(V,-d,axis=1)).sum(1) for d in range(1,5)],axis=1)
ok&=(A<=3).all(1)
A=A[ok]; keys=A[:,0]*64+A[:,1]*16+A[:,2]*4+A[:,3]
cnt=Counter(keys.tolist())
total=sum(v*cnt.get((3-k//64)*64+(3-k//16%4)*16+(3-k//4%4)*4+(3-k%4),0) for k,v in cnt.items())
print('labelled admissible rows',total)
reps=[[int(c) for c in l.split()[1]] for l in open('reps2.txt')]
def rel(w):
    m={};return tuple(m.setdefault(x,len(m)) for x in w)
G=(720*9)**2*6*2; tot=0
for x in reps:
    sides=[x[:9],x[9:]]; st=0
    for a in (1,2,4,5,7,8):
        for sw in range(2):
            for s0 in range(9):
                for s1 in range(9):
                    good=True; p=1
                    for t,sh in ((0,s0),(1,s1)):
                        src=sides[t^sw]; w=[src[(a*u+sh)%9] for u in range(9)]
                        if rel(w)!=rel(sides[t]): good=False;break
                        p*=factorial(6-len(set(sides[t])))
                    if good: st+=p
    assert G%st==0; tot+=G//st
print('sum of orbit sizes',tot)
