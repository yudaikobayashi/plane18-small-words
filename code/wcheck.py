# Independent re-check (pure Python) of the W-invariant cyclic case: starters invariant under x->g x (all, no class reduction),
# options = W-orbits of matchings of Z_p^* compatible with the starter, exact cover of edges + translation pair-orbits.
import sys, itertools, time
p=int(sys.argv[1]); g=int(sys.argv[2])
W=[1]; 
while True:
    m=W[-1]*g%p
    if m==1: break
    W.append(m)
def orbkey(e,f):
    best=None
    for t in range(p):
        a=tuple(sorted(((e[0]+t)%p,(e[1]+t)%p))); b=tuple(sorted(((f[0]+t)%p,(f[1]+t)%p)))
        k=min(a,b)+max(a,b)
        if best is None or k<best: best=k
    return best
E=list(itertools.combinations(range(p),2))
OK={}
for e,f in itertools.combinations(E,2):
    if set(e)&set(f): continue
    OK[(e,f)]=OK[(f,e)]=orbkey(e,f)
allorb=set(OK.values())
def starters():
    res=[]
    def rec(rem,used,cur):
        if not rem: res.append(frozenset(cur)); return
        a=rem[0]
        for b in rem[1:]:
            d=min((a-b)%p,(b-a)%p)
            if d in used: continue
            rec([v for v in rem if v not in (a,b)],used|{d},cur+[(a,b)])
    rec(list(range(1,p)),frozenset(),[]); return res
mul=lambda e,m: tuple(sorted((e[0]*m%p,e[1]*m%p)))
inv=[s for s in starters() if all(frozenset(mul(e,m) for e in s)==s for m in W)]
print("p",p,"|W|",len(W),"invariant starters",len(inv),flush=True)
total=0
for st in inv:
    t0=time.time()
    banE=set(st)|{e for e in E if 0 in e}; banO={OK[(e,f)] for e,f in itertools.combinations(st,2)}
    # W-orbit options built directly: generate matchings M with M invariant set {mM} pairwise compatible
    opts=[]; seen=set()
    def rec(rem,cur,used):
        if not rem:
            key=frozenset(cur)
            if key in seen: return
            orbit={frozenset(mul(e,m) for e in cur) for m in W}
            for M in orbit: seen.add(M)
            edges=[e for M in orbit for e in M]
            if len(set(edges))!=len(edges) or set(edges)&banE: return
            os_=[OK[(e,f)] for M in orbit for e,f in itertools.combinations(sorted(M),2)]
            if len(set(os_))!=len(os_) or set(os_)&banO: return
            opts.append((frozenset(edges),frozenset(os_))); return
        a=rem[0]
        for b in rem[1:]:
            e=(a,b)
            if e in banE: continue
            new=[OK[(e,f)] for f in cur]
            if any(o in used or o in banO for o in new) or len(set(new))<len(new): continue
            rec([v for v in rem if v not in (a,b)],cur+[e],used|set(new))
    rec(list(range(1,p)),[],frozenset())
    needE={e for e in E if 0 not in e}-banE; needO=allorb-banO
    # exact cover by simple recursion (choose uncovered item with fewest options)
    nodes=[0]; sols=[0]
    def solve(remE,remO,avail):
        nodes[0]+=1
        if not remE and not remO: sols[0]+=1; return
        best=None
        for it in list(remE)+list(remO):
            c=[o for o in avail if (it in o[0] if isinstance(it[0],int) and len(it)==2 else it in o[1])]
            if best is None or len(c)<len(best[1]): best=(it,c)
            if len(c)==0: return
        for o in best[1]:
            na=[q for q in avail if not (q[0]&o[0]) and not (q[1]&o[1])]
            solve(remE-o[0],remO-o[1],na)
    solve(needE,needO,opts)
    total+=sols[0]
    print(sorted(st),"options",len(opts),"nodes",nodes[0],"solutions",sols[0],round(time.time()-t0,1),"s",flush=True)
print("TOTAL solutions",total)
