import itertools, subprocess, os
pts=[]
for v in itertools.product(range(3),repeat=3):
    if v==(0,0,0): continue
    f=next(x for x in v if x); w=tuple((x*pow(f,-1,3))%3 for x in v)
    if w not in pts: pts.append(w)
lines=[[i for i,p in enumerate(pts) if sum(a*b for a,b in zip(p,l))%3==0] for l in pts]
opts={0:[3,9],1:[1,7],2:[5],3:[3,9],4:[7]}
vecs=set()
for k in (0,3,6,9,12):
    seen=set()
    for T in itertools.combinations(range(13),k):
        Ts=set(T); ts=tuple(sorted(len(Ts.intersection(L)) for L in lines))
        if ts in seen: continue
        seen.add(ts)
        from collections import Counter
        cnt=Counter(ts)
        # distribute each t-count among its options
        choices=[]
        for t,c in cnt.items():
            o=opts[t]
            if len(o)==1: choices.append([{o[0]:c}])
            else: choices.append([{o[0]:c-j,o[1]:j} for j in range(c+1)])
        for combo in itertools.product(*choices):
            g={}
            for d in combo:
                for kk,vv in d.items():
                    if vv: g[kk]=g.get(kk,0)+vv
            if g.get(9,0)<=4 and g.get(7,0)<=8: vecs.add((k,tuple(sorted(g.items()))))
P=r"C:\Users\yudai\AppData\Local\Programs\Python\Python312\python.exe"
res={}
for k,v in sorted(vecs):
    cong=",".join("%d:%d"%(i,c) for i,c in v)
    out=subprocess.run([P,"oddset_lp.py","18","27","odd"],env=dict(os.environ,CONG=cong,MOD="3"),capture_output=True,text=True,timeout=300).stdout.split("\n")[0]
    ok='-> 0' in out; res.setdefault(k,[0,0]); res[k][0 if ok else 1]+=1
print('per |T cap pi0|: [feasible, infeasible]',res)
