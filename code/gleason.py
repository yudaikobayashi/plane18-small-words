# Weight enumerator of the extended binary code of a plane of order 18: doubly-even self-dual [344,172,20], A20 = 343.
# Gleason: W = sum_{i=0}^{14} a_i g1^(43-3i) g2^i, in t = y^4 (x=1): g1 = 1+14t+t^2, g2 = t(1-t)^4.
import sympy as sp
from fractions import Fraction as F
t=sp.symbols('t')
g1=sp.Poly(1+14*t+t**2,t); g2=sp.Poly(t*(1-t)**4,t)
basis=[(g1**(43-3*i))*(g2**i) for i in range(15)]
B=[[int(b.coeff_monomial(t**k)) for k in range(87)] for b in basis]   # B[i][k]
# unknown A_{4k}, k=6..14 (weights 24..56); known k=0..5
known={0:1,1:0,2:0,3:0,4:0,5:343}
# solve a_i from A_{4k}, k=0..14 (triangular since basis i starts at t^i with coeff 1)
U=sp.symbols('A24 A28 A32 A36 A40 A44 A48 A52 A56')
Avals=[known[k] if k in known else U[k-6] for k in range(15)]
a=[]
for k in range(15):
    s=Avals[k]-sum(a[i]*B[i][k] for i in range(k))
    assert B[k][k]==1; a.append(sp.expand(sp.Integer(1)*s))
A=[sp.expand(sum(a[i]*B[i][k] for i in range(15))) for k in range(87)]
import pickle; pickle.dump((U,A),open('gleason.pkl','wb'))
for k in (15,16,17,18,19,20,43):
    print(4*k, sp.Poly(A[k],*U).coeffs()[:3], '...')
