# Odd 27-set T preserved by rho (order 5, Fix = PG(2,3)) and sigma (order 3) commuting with rho.
# sigma acts on pi0 = PG(2,3) as an order-3 collineation preserving T0 = T cap pi0 (trivial action impossible: |T0| = 2,7 not = 0 mod 3).
# Fix(sigma) is rho-invariant, so |Fix sigma| = (fixed pts of sigma in pi0) mod 5, in {1,7,13,19}:
#   1 fixed pt in pi0 -> Fix sigma = {w}, one fixed line L (the pi0 line fixed): need w not in T, |L cap T| = 0 mod 3.
#   4 fixed pts (transvection, axis A, center Q) -> |Fix| = 19 = the line A (elation/axis): need |A cap T| = 0 mod 3,
#     every line through Q is fixed: lines M != A through Q have |M cap T| = [Q in T] mod 3.
import itertools
pts=[]
for v in itertools.product(range(3),repeat=3):
    if any(v):
        f=next(x for x in v if x); w=tuple(x*f%3 for x in v)  # f^-1 = f mod 3
        if w not in pts: pts.append(w)
idx={p:i for i,p in enumerate(pts)}
lines=[frozenset(i for i,p in enumerate(pts) if sum(a*b for a,b in zip(p,l))%3==0) for l in pts]
val={0:5,1:1,2:7,3:3,4:9}
def norm(v):
    f=next(x for x in v if x); return tuple(x*f%3 for x in v)
els=set()
for e in itertools.product(range(3),repeat=9):
    A=[e[0:3],e[3:6],e[6:9]]
    perm=tuple(idx[norm(tuple(sum(A[i][j]*p[j] for j in range(3))%3 for i in range(3)))] if any(sum(A[i][j]*p[j] for j in range(3))%3 for i in range(3)) else -1 for p in pts)
    if -1 in perm or len(set(perm))<13: continue
    if all(perm[i]==i for i in range(13)): continue
    if all(perm[perm[perm[i]]]==i for i in range(13)): els.add(perm)
print('order-3 elements',len(els))
def typ(T):
    f={}
    for L in lines: k=val[len(T&L)]; f[k]=f.get(k,0)+1
    return tuple(sorted(f.items()))
res={}
for k in (2,7):
    for Ts in itertools.combinations(range(13),k):
        T=frozenset(Ts); key=(k,typ(T)); ok=False
        for s in els:
            if frozenset(s[i] for i in T)!=T: continue
            fix=[i for i in range(13) if s[i]==i]
            flines=[L for L in lines if frozenset(s[i] for i in L)==L]
            if len(fix)==1:
                w=fix[0]; L=flines[0]
                if w in T or val[len(T&L)]%3: continue
                ok=True
            else:
                A=[L for L in flines if L>=set(fix)][0]
                if val[len(T&A)]%3: continue
                Q=[q for q in A if all(L in flines for L in lines if q in L)][0]
                if all((val[len(T&M)]-(Q in T))%3==0 for M in lines if Q in M and M!=A): ok=True
        r=res.setdefault(key,[0,0]); r[0]+=1; r[1]+=ok
for key,(c,o) in sorted(res.items()): print(key,'subsets',c,'admit sigma',o)
