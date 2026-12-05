import pickle, numpy as np
from collections import Counter
D=pickle.load(open('levels.pkl','rb')); G=D['G']; L=D['levels']
def cyc(p):
    seen=[0]*18;c=Counter()
    for i in range(18):
        if not seen[i]:
            l=0;j=i
            while not seen[j]: seen[j]=1;j=p[j];l+=1
            c[l]+=1
    return c
def mul(p,q): return tuple(p[i] for i in q)
def inv(p):
    r=[0]*18
    for i,x in enumerate(p): r[x]=i
    return tuple(r)
for H in L[81]:
    S=[G[i] for i in H]; Ss=set(S)
    orders=Counter(max(cyc(p)) for p in S)
    t3=Counter(cyc(p)[3] for p in S if max(cyc(p))==3)
    Z=[p for p in S if all(mul(p,q)==mul(q,p) for q in S)]
    comm={mul(mul(inv(a),inv(b)),mul(a,b)) for a in S for b in S}
    # derived subgroup closure
    Dg=set(comm)
    while True:
        new={mul(a,b) for a in Dg for b in Dg}|Dg
        if new==Dg: break
        Dg=new
    cubes={mul(p,mul(p,p)) for p in S}
    orb=sorted(len({p[x] for p in S}) for x in (0,9))
    print("orders",dict(orders),"3cyc",dict(t3),"|Z|",len(Z),"|G'|",len(Dg),"#cubes",len(cubes),"orbits(0,9)",orb,
          "Zcyc",sorted(cyc(p)[3] for p in Z))
