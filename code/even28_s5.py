import itertools, subprocess, os
pts=[]
for v in itertools.product(range(3),repeat=3):
    if v==(0,0,0): continue
    f=next(x for x in v if x); w=tuple((x*pow(f,-1,3))%3 for x in v)
    if w not in pts: pts.append(w)
lines=[[i for i,p in enumerate(pts) if sum(a*b for a,b in zip(p,l))%3==0] for l in pts]
val={1:6,2:2,3:8,4:4}
vecs=set()
for k in (3,8,13):
    for T in itertools.combinations(range(13),k):
        Ts=set(T); f={}; z=0
        for L in lines:
            t=len(Ts.intersection(L))
            if t==0: z+=1
            else: f[val[t]]=f.get(val[t],0)+1
        for ten in range(0,min(z,2)+1):
            g=dict(f); 
            if ten: g[10]=ten
            if z-ten: g[0]=z-ten
            vecs.add((k,tuple(sorted(g.items()))))
P=r"C:\Users\yudai\AppData\Local\Programs\Python\Python312\python.exe"
for k,v in sorted(vecs):
    cong=",".join("%d:%d"%(i,c) for i,c in v)
    out=subprocess.run([P,"oddset_lp.py","18","28","even"],env=dict(os.environ,CONG=cong),capture_output=True,text=True,timeout=300).stdout.split("\n")[0]
    print(k,v,'->','feasible' if '-> 0' in out else 'INFEASIBLE')
