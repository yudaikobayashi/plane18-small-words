# Split weight enumerator of the extended code of a plane of order n = 2 mod 4 (length L=n^2+n+2):
#  A_w (Gleason) and o_w = #words of weight w through infinity (odd sets of size w-1), via the
#  degree-1 harmonic enumerator J(w)=o_w - w A_w/L  (harm2.space(L,1)).
# Usage: lam.py n  -> sets all unknowns between n+2 and the last free weight to their 'minimal' values
#        (A_{n+2}=o_{n+2}=N lines, everything else zero) and prints forced counts.
import sys, sympy as sp
from fractions import Fraction as F
from harm2 import space
n=int(sys.argv[1]); N=n*n+n+1; L=N+1
t=sp.symbols('t')
g1=sp.Poly(1+14*t+t**2,t); g2=sp.Poly(t*(1-t)**4,t)
m=L//8  # degree in t of W = L/4 ; basis g1^(L/8-3i) g2^i
K=L//4
basis=[(g1**(L//8-3*i))*(g2**i) for i in range(L//24+1)]
Bc=[[int(b.coeff_monomial(t**k)) for k in range(K+1)] for b in basis]
nb=len(basis)
# known A at weights 0..4(nb-1): A0=1, A_{n+2}=N, others 0
def Avec(Aknown):
    a=[]
    for k in range(nb):
        s=Aknown[k]-sum(a[i]*Bc[i][k] for i in range(k)); a.append(s)
    return [sum(a[i]*Bc[i][k] for i in range(nb)) for k in range(K+1)]
Ak=[0]*nb; Ak[0]=1; Ak[(n+2)//4]=N
A=Avec(Ak)
S=space(L,1)
M=sp.Matrix([[int(b[4*k]) for b in S] for k in range(K+1)])
# known J at weights 4k for k< len(S)+? : J(0..)=0 except J(n+2)=N-(n+2)N/L
nfree=len(S)
Jk={k:F(0) for k in range(1,nfree+1)}
Jk[(n+2)//4]=F(N)-F((n+2)*N,L)
rows=list(range(1,nfree+1))
sol=M.extract(rows,list(range(nfree))).solve(sp.Matrix([sp.Rational(Jk[k].numerator,Jk[k].denominator) for k in rows]))
J=M*sol
print('n',n,'L',L,'Gleason free',nb,'harmonic dim',nfree)
neg=[]
for k in range(K+1):
    w=4*k; o=J[k]+sp.Rational(w,L)*A[k]; e=A[k]-o
    if A[k]!=0 and w<=L//2:
        if k<=(n+2)//4+12: print(w,'A=',A[k],'o(odd %d-sets)='%(w-1),o,'e(even)=',e)
    if o<0 or e<0 or o!=int(o): neg.append(w)
print('violations (neg or nonint):',neg[:10])
