# odd 27-set T preserved by an order-5 collineation: fixed lines (PG(2,3)) give y_i = f_i (mod 5).
import itertools, subprocess, sys, os
import numpy as np
# PG(2,3)
pts=[]
for v in itertools.product(range(3),repeat=3):
    if v==(0,0,0): continue
    # normalize: first nonzero = 1
    f=next(x for x in v if x)
    w=tuple((x*pow(f,-1,3))%3 for x in v)
    if w not in pts: pts.append(w)
lines=[[i for i,p in enumerate(pts) if sum(a*b for a,b in zip(p,l))%3==0] for l in pts]
val={0:5,1:1,2:7,3:3,4:9}
fvecs={}
for k in (2,7,12):
    for Tset in itertools.combinations(range(13),k):
        Ts=set(Tset); f={}
        for L in lines:
            t=len(Ts.intersection(L)); f[val[t]]=f.get(val[t],0)+1
        key=(k,tuple(sorted(f.items())))
        fvecs[key]=fvecs.get(key,0)+1
for key,c in fvecs.items(): print(key,c)
