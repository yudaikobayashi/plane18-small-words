# weight-24 even set preserved by an order-3 collineation whose fixed structure is a subplane PG(2,3)
import itertools, subprocess, os
pts=[]
for v in itertools.product(range(3),repeat=3):
    if v==(0,0,0): continue
    f=next(x for x in v if x); w=tuple((x*pow(f,-1,3))%3 for x in v)
    if w not in pts: pts.append(w)
lines=[[i for i,p in enumerate(pts) if sum(a*b for a,b in zip(p,l))%3==0] for l in pts]
vecs=set()
for k in (0,3,6,9,12):
    for T in itertools.combinations(range(13),k):
        Ts=set(T); f={}; z=0; bad=False
        for L in lines:
            t=len(Ts.intersection(L))
            if t==0: z+=1
            else:
                v={1:4,2:2,3:6,4:4}[t]; f[v]=f.get(v,0)+1
        for six in range(0,z+1):
            g=dict(f)
            if six: g[6]=g.get(6,0)+six
            if z-six: g[0]=g.get(0,0)+z-six
            if g.get(6,0)<=4: vecs.add((k,tuple(sorted(g.items()))))
P=r"C:\Users\yudai\AppData\Local\Programs\Python\Python312\python.exe"
for k,v in sorted(vecs):
    cong=",".join("%d:%d"%(i,c) for i,c in v)
    out=subprocess.run([P,"oddset_lp.py","18","24","even"],env=dict(os.environ,CONG=cong,MOD="3"),capture_output=True,text=True,timeout=300).stdout.split("\n")[0]
    print(k,v,'->','feasible' if '-> 0' in out else 'INFEASIBLE',flush=True)
