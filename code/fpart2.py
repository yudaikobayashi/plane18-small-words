import sympy as sp
from fractions import Fraction as Fr
t=sp.symbols('t')
g1=sp.Poly(1+14*t+t**2,t); g2=sp.Poly(t*(1-t)**4,t)
basis=[(g1**(43-3*i))*(g2**i) for i in range(15)]
B=[[int(b.coeff_monomial(t**k)) for k in range(87)] for b in basis]
U=sp.symbols('A20 A24 A28 A32 A36 A40 A44 A48 A52 A56')
Avals=[1,0,0,0,0]+list(U)
a=[]
for k in range(15):
    s=Avals[k]-sum(a[i]*B[i][k] for i in range(k)); a.append(sp.expand(s))
A=[sp.expand(sum(a[i]*B[i][k] for i in range(15))) for k in range(87)]
p=19
coef=[[int(sp.Poly(A[k],*U).coeff_monomial(u))%p for u in U] for k in range(87)]
const=[int(A[k].subs({u:0 for u in U}))%p for k in range(87)]
def Nvals(s,u):
    d={(4,0):Fr(u),(8,0):Fr(s),(12,0):Fr(2652-10*s-13*u,11),(16,0):Fr(153-s+2*u,11),
       (1,1):Fr(3*s+5*u-558,88),(5,1):Fr(13*s-37*u-306,22),(9,1):Fr(-5*s+13*u+2210,4),(13,1):Fr(13*s-37*u-306,22),(17,1):Fr(3*s+5*u-558,88),
       (2,2):Fr(153-s+2*u,11),(6,2):Fr(2652-10*s-13*u,11),(10,2):Fr(s),(14,2):Fr(u),(18,2):Fr(1),(0,0):Fr(1)}
    return d
def rank_mod(M):
    M=[r[:] for r in M]; r=0
    for c in range(len(M[0])):
        piv=next((i for i in range(r,len(M)) if M[i][c]%p),None)
        if piv is None: continue
        M[r],M[piv]=M[piv],M[r]; inv=pow(M[r][c],-1,p); M[r]=[x*inv%p for x in M[r]]
        for i in range(len(M)):
            if i!=r and M[i][c]%p: f=M[i][c]; M[i]=[(x-f*y)%p for x,y in zip(M[i],M[r])]
        r+=1
    return r
cands=0; ok=0; okl=[]
for s in range(0,1025):
    for u in range(0,1025):
        d=Nvals(s,u)
        if any(v.denominator!=1 or v<0 for v in d.values()): continue
        if d[(1,1)]<1: continue
        if sum(d.values())!=1024: continue
        cands+=1
        I={}
        for (aa,bb),v in d.items(): I[19*aa+bb]=I.get(19*aa+bb,0)+int(v)
        rows=[]
        for k in range(87):
            w=4*k; rows.append(coef[k]+[(I.get(w,0)-const[k])%p])
        rc=rank_mod([r[:-1] for r in rows]); ra=rank_mod(rows)
        if ra==rc: ok+=1; okl.append((s,u,int(d[(1,1)])))
print('integer split enumerators',cands,'consistent mod 19:',ok)
print(okl); print("N11 values",sorted(set(x[2] for x in okl)))
