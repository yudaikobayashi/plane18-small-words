# independent numpy count of admissible rows for L=9,K=6
import numpy as np, collections
L=9;K=6
c=np.arange(K**L,dtype=np.int64)
W=np.stack([(c//K**(L-1-u))%K for u in range(L)],1).astype(np.int8)
ok=np.ones(len(W),bool)
for cl in range(3):
    for r in range(K): ok&=(W[:,cl::3]==r).sum(1)<=2
W=W[ok]; print("side fns with (b):",len(W))
A=np.stack([(W==np.roll(W,-d,1)).sum(1) for d in range(1,5)],1)
key=A[:,0]*1000+A[:,1]*100+A[:,2]*10+A[:,3]
cnt=collections.Counter(key.tolist())
tot=0
for k,v in cnt.items():
    a=[k//1000,k//100%10,k//10%10,k%10]
    if max(a)>3: continue
    b=[3-x for x in a]; kb=b[0]*1000+b[1]*100+b[2]*10+b[3]
    tot+=v*cnt.get(kb,0)
print("admissible rows:",tot)
