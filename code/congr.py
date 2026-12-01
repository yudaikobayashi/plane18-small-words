# Congruences on the weight enumerator of the extended code of a plane of order 18 under a collineation of prime order p
# (orbits on the 344 coordinates given). A_w = sum of unknowns with integer coefficients (Gleason, triangular).
# Non-invariant words come in p-orbits, so A_w = I_w (mod p); I_w = 0 unless w is a possible union-of-orbits size.
import sympy as sp, sys, itertools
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
def run(p, orbit_sizes):
    # achievable invariant weights: subset sums of orbit sizes
    ach={0}
    for s in orbit_sizes: ach|={x+s for x in ach}
    rows=[]
    for k in range(87):
        w=4*k
        if w not in ach:
            rows.append([int(sp.Poly(A[k],*U).coeff_monomial(u))%p for u in U]+[(-int(A[k].subs({u:0 for u in U})))%p])
    if not rows: print("p",p,"no equations (every weight achievable by invariant words)"); return
    M=sp.Matrix(rows)
    # solve over GF(p): rank of coefficient vs augmented
    def rank_mod(Mx):
        Mx=[list(r) for r in Mx.tolist()]; r=0; cols=len(Mx[0])
        for c in range(cols):
            piv=next((i for i in range(r,len(Mx)) if Mx[i][c]%p),None)
            if piv is None: continue
            Mx[r],Mx[piv]=Mx[piv],Mx[r]; inv=pow(Mx[r][c],-1,p)
            Mx[r]=[x*inv%p for x in Mx[r]]
            for i in range(len(Mx)):
                if i!=r and Mx[i][c]%p: f=Mx[i][c]; Mx[i]=[(x-f*y)%p for x,y in zip(Mx[i],Mx[r])]
            r+=1
        return r
    rc=rank_mod(M[:, :len(U)]); ra=rank_mod(M)
    print('p',p,'orbits',sorted(set(orbit_sizes)),'equations',len(rows),'rank coef',rc,'rank aug',ra,'->','INCONSISTENT' if ra>rc else 'consistent')
# sigma19: fixes P and infinity, 18 orbits of 19
run(19,[1,1]+[19]*18)
# sigma7 (fixed-point-free on points, 49 orbits of 7) + infinity
run(7,[1]+[7]*49)
# sigma5: fixes 13 points (PG(2,3)) + infinity, 66 orbits of 5
run(5,[1]*14+[5]*66)
# order 3 with f fixed points
for f in (1,7,13,19): run(3,[1]*(f+1)+[3]*((343-f)//3))
