# Even 28-set S preserved by rho (order 5, Fix = pi0 = PG(2,3)) and a commuting sigma of order 3.
# Fixed line L of rho: |L cap S| determined mod 5 by t=|L cap S cap pi0|: allowed {1:6,2:2,3:8,4:4,0:(0,10)}.
# sigma: |S cap Fix sigma| = 28 = 1 mod 3.  Trivial on pi0 -> Fix sigma = pi0 (need |S0| = 1 mod 3).
# 1 fixed pt w (fixed line L): Fix = {w}: need w in S, some allowed value of |L cap S| = 1 mod 3.
# transvection (axis A, center Q): Fix = A: allowed |A cap S| = 1 mod 3; lines M through Q: allowed |M cap S| = [Q in S] mod 3.
import itertools
pts=[]
for v in itertools.product(range(3),repeat=3):
    if any(v):
        f=next(x for x in v if x); w=tuple(x*f%3 for x in v)
        if w not in pts: pts.append(w)
idx={p:i for i,p in enumerate(pts)}
lines=[frozenset(i for i,p in enumerate(pts) if sum(a*b for a,b in zip(p,l))%3==0) for l in pts]
val={1:(6,),2:(2,),3:(8,),4:(4,),0:(0,10)}
def norm(v):
    f=next(x for x in v if x); return tuple(x*f%3 for x in v)
els=set()
for e in itertools.product(range(3),repeat=9):
    A=[e[0:3],e[3:6],e[6:9]]; im=[]
    for p in pts:
        w=tuple(sum(A[i][j]*p[j] for j in range(3))%3 for i in range(3))
        if not any(w): break
        im.append(idx[norm(w)])
    else:
        if len(set(im))==13 and any(im[i]!=i for i in range(13)) and all(im[im[im[i]]]==i for i in range(13)): els.add(tuple(im))
def typ(T):
    f={}
    for L in lines:
        k=len(T&L); f[k]=f.get(k,0)+1
    return tuple(sorted(f.items()))
def ok_val(L,S,r): return any(x%3==r for x in val[len(S&L)])
res={}
for k in (3,8,13):
    for Ss in itertools.combinations(range(13),k):
        S=frozenset(Ss); key=(k,typ(S)); good=[]
        if k%3==1: good.append('trivial')
        for s in els:
            if frozenset(s[i] for i in S)!=S: continue
            fix=[i for i in range(13) if s[i]==i]; fl=[L for L in lines if frozenset(s[i] for i in L)==L]
            if len(fix)==1:
                if fix[0] in S and ok_val(fl[0],S,1): good.append('w')
            else:
                A=[L for L in fl if L>=set(fix)][0]
                Q=[q for q in A if all(L in fl for L in lines if q in L)][0]
                if ok_val(A,S,1) and all(ok_val(M,S,int(Q in S)) for M in lines if Q in M and M!=A): good.append('tv')
        r=res.setdefault(key,[0,set()]); r[0]+=1; r[1]|=set(good)
for key,(c,g) in sorted(res.items()): print(key,c,sorted(g))
