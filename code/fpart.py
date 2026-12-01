# sigma of order 19: contracted fixed code F = self-dual [20,10] on 18 orbit coords + 2 fixed coords (P, infinity).
# Word types (a,b): 19a+b = weight in C^, doubly even => a = b mod 4; min weight 20 => no (0,2).
import sympy as sp, itertools, pickle
x1,y1,x2,y2=sp.symbols('x1 y1 x2 y2')
allowed=[(a,b) for b in range(3) for a in range(19) if (a-b)%4==0 and (a,b)!=(0,2)]
N={ab:(1 if ab==(0,0) else sp.Symbol('N_%d_%d'%ab)) for ab in allowed}
W=sum(N[(a,b)]*x1**(18-a)*y1**a*x2**(2-b)*y2**b for (a,b) in allowed)
Wd=sp.expand(W.subs({x1:x1+y1,y1:x1-y1,x2:x2+y2,y2:x2-y2},simultaneous=True)/1024)
eqs=[]
P=sp.Poly(sp.expand(Wd-W),x1,y1,x2,y2)
eqs=[c for c in P.coeffs()]
syms=[N[ab] for ab in allowed if ab!=(0,0)]
sol=sp.linsolve(eqs,syms)
print('unknowns',len(syms),'solution:',sol)
pickle.dump((allowed,syms,sol),open('fpart.pkl','wb'))
