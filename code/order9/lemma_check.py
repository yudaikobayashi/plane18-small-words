# Sanity check of the three-cosets lemma in PG(2,8) and PG(2,64)? (PG(2,8) only): element g of order 9,
# every line lambda with Stab_<g>(lambda) <= <g^3>, every point orbit O of length 9: lambda cannot meet all 3 <g^3>-orbits of O.
import itertools
# GF(8) = F2[x]/(x^3+x+1)
def mul8(a,b):
    r=0
    for i in range(3):
        if b>>i&1: r^=a<<i
    for i in (4,3):
        if r>>i&1: r^=0b1011<<(i-3)
    return r
inv8={a:[b for b in range(1,8) if mul8(a,b)==1][0] for a in range(1,8)}
# GF(64)=GF(8)[y]/(y^2+y+c) irreducible: find c
def irr(c): return all((mul8(y,y)^y^c)!=0 for y in range(8))
c=[c for c in range(1,8) if irr(c)][0]
# element (u,v)=u+v*y ; multiplication
def m64(p,q):
    a,b=p; d,e=q
    # (a+by)(d+ey)=ad+(ae+bd)y+be y^2, y^2=y+c
    be=mul8(b,e)
    return (mul8(a,d)^mul8(be,c), mul8(a,e)^mul8(b,d)^be)
def pw(p,n):
    r=(1,0)
    for _ in range(n): r=m64(r,p)
    return r
allel=[(a,b) for a in range(8) for b in range(8) if (a,b)!=(0,0)]
def order(p):
    k=1;q=p
    while q!=(1,0): q=m64(q,p);k+=1
    return k
alpha=[p for p in allel if order(p)==9][0]
# matrix of x -> alpha*x on GF(64)=GF(8)^2 basis (1,y), plus third coordinate fixed
c1=m64(alpha,(1,0)); c2=m64(alpha,(0,1))
G=[[c1[0],c2[0],0],[c1[1],c2[1],0],[0,0,1]]
def norm(v):
    for x in v:
        if x: iv=inv8[x]; return tuple(mul8(iv,y) for y in v)
pts=sorted({norm(v) for v in itertools.product(range(8),repeat=3) if any(v)})
def app(M,v):
    return norm(tuple(mul8(M[i][0],v[0])^mul8(M[i][1],v[1])^mul8(M[i][2],v[2]) for i in range(3)))
lines=pts  # line [a]: a.x=0
def on(p,l): return (mul8(p[0],l[0])^mul8(p[1],l[1])^mul8(p[2],l[2]))==0
gp={p:app(G,p) for p in pts}
linepts={l:frozenset(p for p in pts if on(p,l)) for l in lines}
setline={v:k for k,v in linepts.items()}
def gl(l): return setline[frozenset(gp[p] for p in linepts[l])]
def powmap(f,x,k):
    for _ in range(k): x=f(x)
    return x
assert all(powmap(lambda p:gp[p],p,9)==p for p in pts)
orbits=[];seen=set()
for p in pts:
    if p in seen: continue
    o=[p]
    while gp[o[-1]]!=p: o.append(gp[o[-1]])
    seen|=set(o); orbits.append(o)
print('point orbit lengths',sorted(len(o) for o in orbits))
bad=0;tested=0;near=0
for l in lines:
    if any(powmap(gl,l,k)==l for k in (1,2,4,5,7,8)): continue
    for o in orbits:
        if len(o)!=9: continue
        res={e%3 for e in range(9) if o[e] in linepts[l]}
        tested+=1
        if len(res)==3: bad+=1
        if len(res)==2: near+=1
print('tested',tested,'violations',bad,'meeting two cosets',near)
