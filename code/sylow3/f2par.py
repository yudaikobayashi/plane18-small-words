# Case F2 (|P|=81 acting faithfully on A = l\{Q}, no central elation): off-l action is semiregular
# (Burnside argument), so parity lemma for (H, chi) reduces to: #H-orbits on A with stabilizer in ker chi
# is even, for every subgroup H and every nontrivial cyclic quotient H/N of order 3 or 9.
import pickle, itertools
from collections import Counter
D=pickle.load(open('levels.pkl','rb')); G=D['G']; L=D['levels']
def mul(p,q): return tuple(p[i] for i in q)
def close(gens):
    e=tuple(range(18)); S={e}; fr=[e]
    while fr:
        nf=[]
        for x in fr:
            for g in gens:
                y=mul(g,x)
                if y not in S: S.add(y); nf.append(y)
        fr=nf
    return frozenset(S)
def subgroups(P):
    subs={close([])}; fr=list(subs)
    while fr:
        nf=[]
        for H in fr:
            for x in P:
                if x in H: continue
                K=close(list(H)+[x]) if len(H)<len(P) else None
                if K is not None and K not in subs: subs.add(K); nf.append(K)
        fr=nf
    return subs
def normal_cyclic_quotients(H, subsH):
    res=[]
    for N in subsH:
        if len(N)==len(H) or len(H)//len(N) not in (3,9): continue
        # N normal?
        if not all(mul(mul(h,n),tuple(sorted(range(18),key=lambda i:h[i])))in N for h in H for n in N): continue
        # H/N cyclic: exists h with h^(|H/N|/3) not in N ... cyclic iff some coset generates
        m=len(H)//len(N)
        cyc=False
        for h in H:
            x=h; k=1
            while x not in N: x=mul(x,h); k+=1
            if k==m: cyc=True; break
        if cyc: res.append(N)
    return res
for idx,Hl in enumerate(L[81]):
    P=frozenset(G[i] for i in Hl)
    subs=subgroups(P)
    print("class",idx,"#subgroups",len(subs),Counter(len(s) for s in subs))
    bad=0; tested=0
    for H in subs:
        if len(H)==1: continue
        subsH=[S for S in subs if S<=H]
        orbs=[]; seen=set()
        for x in range(18):
            if x in seen: continue
            o={h[x] for h in H}; seen|=o
            stab=frozenset(h for h in H if h[x]==x); orbs.append(stab)
        for N in normal_cyclic_quotients(H,subsH):
            tested+=1
            s=sum(1 for st in orbs if st<=N)+324//len(H)
            if s%2: bad+=1
    print("  tested",tested,"odd",bad)
