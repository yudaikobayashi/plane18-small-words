# refine F1 survivors: for every subgroup Sbar of order 9 of Pbar, 9 | sum_{g in Sbar} phi(g) (points)
# and dually; phi(g)=9 if (fixA,fixB)=(3,3), fixB if fixA=0 (order 3), else 0.
import pickle, itertools
from collections import Counter
exec(open('f1pairs.py').read().split('inv=[inv_(H)')[0])
surv=pickle.load(open('f1surv.pkl','rb'))
def close(gs):
    S={E};fr=[E]
    while fr:
        nf=[]
        for x in fr:
            for g in gs:
                y=mul(g,x)
                if y not in S:S.add(y);nf.append(y)
        fr=nf
    return frozenset(S)
sub9={}
for ia,H in enumerate(groups):
    s=set()
    for x in H:
        for y in H:
            S=close([x,y])
            if len(S)==9: s.add(S)
    sub9[ia]=list(s)
res=[]
for ia,ib,imgs,abc in surv:
    HA=groups[ia]; gA=gens_of(HA); wA=words(HA,gA)
    phi={x:evalw(wA[x],imgs) for x in HA}
    def ph(x,dual):
        if order(x)!=3: return 0
        fa,fb=fix(x),fix(phi[x])
        if dual: fa,fb=fb,fa
        if fa==3: return 9
        if fa==0: return fb
        return 0
    ok=True
    for S in sub9[ia]:
        for d in (0,1):
            if sum(ph(x,d) for x in S)%9: ok=False
    if ok: res.append((ia,ib,imgs,abc))
print("survivors",len(surv),"->",len(res))
print(Counter((r[0],r[1]) for r in res).most_common(30))
print(Counter(r[3] for r in res))
pickle.dump(res,open('f1surv2.pkl','wb'))
