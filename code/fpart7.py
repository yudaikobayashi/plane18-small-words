# sigma of order 7, fixed-point-free: contracted fixed code F = self-dual [50,25] on 49 orbit coords + infinity.
# Word type (a,b): weight 7a+b in C^, doubly even => a = b (mod 4); min weight 20 => (1,1) excluded.
import sympy as sp
x1,y1,x2,y2=sp.symbols('x1 y1 x2 y2')
allowed=[(a,b) for b in range(2) for a in range(50) if (a-b)%4==0 and (a,b)!=(1,1)]
N={ab:(1 if ab==(0,0) else sp.Symbol('N_%d_%d'%ab)) for ab in allowed}
W=sum(N[(a,b)]*x1**(49-a)*y1**a*x2**(1-b)*y2**b for (a,b) in allowed)
Wd=sp.expand(W.subs({x1:x1+y1,y1:x1-y1,x2:x2+y2,y2:x2-y2},simultaneous=True)/2**25)
P=sp.Poly(sp.expand(Wd-W),x1,y1,x2,y2)
syms=[N[ab] for ab in allowed if ab!=(0,0)]
sol=sp.linsolve(P.coeffs(),syms)
print('unknowns',len(syms))
s=list(sol)
print('solutions:', 'none' if not s else '')
if s:
    free=sorted(set().union(*[e.free_symbols for e in s[0]]),key=str)
    print('free params',free)
    for ab,e in zip([ab for ab in allowed if ab!=(0,0)],s[0]): print(ab,e)
# integer feasibility
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
keys=[ab for ab in allowed if ab!=(0,0)]
idx={ab:i for i,ab in enumerate(keys)}
A=[];lo=[];hi=[]
for ab,e in zip(keys,s[0]):
    e=sp.together(e); num,den=sp.fraction(e)
    row=np.zeros(len(keys)); row[idx[ab]]=float(den)
    pnum=sp.Poly(num,*free)
    const=float(pnum.coeff_monomial(1))
    for f in free:
        row[idx[tuple(int(x) for x in str(f)[2:].split('_'))]]-=float(pnum.coeff_monomial(f))
    A.append(row); lo.append(const); hi.append(const)
res=milp(c=np.zeros(len(keys)),constraints=LinearConstraint(np.array(A),lo,hi),integrality=np.ones(len(keys)),bounds=Bounds(0,np.inf))
print('ILP',res.status,res.message)
if res.status==0:
    print({k:int(round(v)) for k,v in zip(keys,res.x)})
for key in [(13,1),(17,1),(5,1),(9,1),(4,0)]:
    for sg in (1,-1):
        c=np.zeros(len(keys)); c[idx[key]]=sg
        r=milp(c=c,constraints=LinearConstraint(np.array(A),lo,hi),integrality=np.ones(len(keys)),bounds=Bounds(0,np.inf))
        print(key,'min' if sg==1 else 'max', None if r.status!=0 else int(round(r.x[idx[key]])), r.status)
