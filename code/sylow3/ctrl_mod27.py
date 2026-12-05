# Case F1: z central (Q,l)-elation, Pbar = P/<z> of order 27, admissible on A (points of l\Q) and on
# B (lines through Q other than l).  For each pair of admissible order-27 classes and each isomorphism,
# test the joint fixed-point condition and the Burnside conditions off l (points and lines).
import pickle, itertools, sys
from collections import Counter
D=pickle.load(open('levels.pkl','rb')); G=D['G']; L=D['levels']
def mul(p,q): return tuple(p[i] for i in q)
E=tuple(range(18))
def fix(p): return sum(1 for i in range(18) if p[i]==i)
def order(p):
    k=1;x=p
    while x!=E: x=mul(x,p);k+=1
    return k
groups=[]
for Hl in L[81]:
    H=[G[i] for i in Hl]
    groups.append(H)
def inv_(H):
    Hs=set(H)
    oc=Counter(order(p) for p in H)
    Z=sum(1 for p in H if all(mul(p,q)==mul(q,p) for q in H))
    return (tuple(sorted(oc.items())),Z)
def gens_of(H):
    # small generating set: greedy
    Hs=set(H); gens=[]; cur={E}
    def close(gs):
        S={E};fr=[E]
        while fr:
            nf=[]
            for x in fr:
                for g in gs:
                    y=mul(g,x)
                    if y not in S:S.add(y);nf.append(y)
            fr=nf
        return S
    for p in sorted(H,key=lambda p:-order(p)):
        if p not in cur:
            gens.append(p); cur=close(gens)
            if len(cur)==len(H): break
    return gens
def words(H,gens):
    # express each element as word in gens via BFS
    w={E:()};fr=[E]
    while fr:
        nf=[]
        for x in fr:
            for i,g in enumerate(gens):
                y=mul(g,x)
                if y not in w: w[y]=(i,)+w[x]; nf.append(y)
        fr=nf
    return w
def evalw(word,imgs):
    r=E
    for i in reversed(word): r=mul(imgs[i],r)
    return r
inv=[inv_(H) for H in groups]
allowed={(0,0),(3,3),(6,6),(6,0),(0,6),(12,12),(12,0),(0,12)}
tot=0; surv=[]
for ia,HA in enumerate(groups):
    gA=gens_of(HA); wA=words(HA,gA)
    for ib,HB in enumerate(groups):
        if inv[ia]!=inv[ib]: continue
        HBs=set(HB)
        cands=[[q for q in HB if order(q)==order(g)] for g in gA]
        for imgs in itertools.product(*cands):
            # build map, check hom + bijective
            phi={x:evalw(wA[x],imgs) for x in HA}
            if len(set(phi.values()))!=81: continue
            ok=all(phi[mul(x,y)]==mul(phi[x],phi[y]) for x in gA for y in HA)
            if not ok: continue
            tot+=1
            a=b=c=b2=c2=0; good=True
            for x in HA:
                if order(x)!=3: continue
                pr=(fix(x),fix(phi[x]))
                if pr not in allowed: good=False;break
                if pr==(3,3): a+=1
                elif pr==(0,6): b+=1
                elif pr==(0,12): c+=1
                elif pr==(6,0): b2+=1
                elif pr==(12,0): c2+=1
            if not good: continue
            if (108+9*a+6*b+12*c)%27 or (108+9*a+6*b2+12*c2)%27: continue
            surv.append((ia,ib,imgs,(a,b,c,b2,c2)))
    print(ia,len(surv),tot);sys.stdout.flush()
pickle.dump(surv,open('ctrl_mod27.pkl','wb'))
print("isos",tot,"survivors",len(surv))
print(Counter((s[0],s[1]) for s in surv).most_common(20))
print(Counter(s[3] for s in surv))
# also without the joint-pair filter: range of Sigma phi
