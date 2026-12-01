# Integer feasibility for an odd set T (|T|=t) or even set S in a plane of order n,
# using line counts y_i and point types (lines through a point by intersection size).
import sys, itertools, os
from scipy.optimize import milp, LinearConstraint, Bounds
import numpy as np
n=int(sys.argv[1]); t=int(sys.argv[2]); kind=sys.argv[3]  # 'odd' or 'even'
N=n*n+n+1
sizes=[i for i in range(0,n+2) if (i%2==1 if kind=='odd' else i%2==0)]
def parts(total, maxpart, k):  # multisets of positive ints <= maxpart summing to total, at most k parts
    def rec(rem, mx, left):
        if rem==0: yield (); return
        if left==0: return
        for p in range(min(mx,rem),0,-1):
            for r in rec(rem-p,p,left-1): yield (p,)+r
    return list(rec(total,maxpart,k))
# type of off-point: counts of lines by size; base size b0 (1 for odd, 0 for even)
b0=1 if kind=='odd' else 0
step=2
def types(excess, inT):
    # lines through point: n+1 lines, each size i in sizes; if inT, i>=1 (i counts point itself)
    res=[]
    base = 1 if (inT or kind=='odd') else 0
    if inT and kind=='even': base=2  # line through point of even set has >=2
    # sum over lines of (i-base) = excess, steps of 2
    if excess%2: return []
    for p in parts(excess//2, (n+1-base)//2, n+1):
        c={}
        for q in p: c[base+2*q]=c.get(base+2*q,0)+1
        c[base]=c.get(base,0)+(n+1-len(p))
        if all(i in sizes and i<=n+1 for i in c): res.append(c)
    return res
offbase = 1 if kind=='odd' else 0
offT=types(t-(n+1)*offbase, False)
inbase = 1 if kind=='odd' else 2
inT=types(t-1-(n+1)*(inbase-1), True)
# for in-T points: sum over lines of (i-1) = t-1 -> sum (i-inbase) = t-1-(n+1)(inbase-1)
vars_=[('y',i) for i in sizes]+[('z',k) for k in range(len(offT))]+[('w',k) for k in range(len(inT))]
idx={v:j for j,v in enumerate(vars_)}
A=[];lo=[];hi=[]
def row(d,val):
    r=np.zeros(len(vars_))
    for v,c in d.items(): r[idx[v]]+=c
    A.append(r);lo.append(val);hi.append(val)
row({('y',i):1 for i in sizes},N)
row({('z',k):1 for k in range(len(offT))},N-t)
row({('w',k):1 for k in range(len(inT))},t)
for i in sizes:
    d={('y',i):-(n+1-i)}
    for k,c in enumerate(offT):
        if c.get(i): d[('z',k)]=c[i]
    row(d,0)
    d={('y',i):-i}
    for k,c in enumerate(inT):
        if c.get(i): d[('w',k)]=d.get(('w',k),0)+c[i]
    row(d,0)
# congruences y_i = f_i (mod 5): env CONG='i:f,...' adds integer k_i
if os.environ.get('CONG'):
    cong=dict(tuple(map(int,x.split(':'))) for x in os.environ['CONG'].split(','))
    for i in sizes:
        f=cong.get(i,0)
        vars_.append(('k',i)); idx[('k',i)]=len(vars_)-1
        for r in A: pass
    A=[np.concatenate([r,np.zeros(len(sizes))]) for r in A]
    for i in sizes:
        f=cong.get(i,0); r=np.zeros(len(vars_)); r[idx[('y',i)]]=1; r[idx[('k',i)]]=-int(os.environ.get('MOD','5')); A.append(r); lo.append(f); hi.append(f)
# extra: forbid listed sizes via argv
for a in sys.argv[4:]:
    i=int(a); row({('y',i):1},0)
import os
cobj=np.zeros(len(vars_))
if os.environ.get("OBJ"): cobj[idx[("y",int(os.environ["OBJ"]))]]=float(os.environ.get("SGN","1"))
res=milp(c=cobj,constraints=LinearConstraint(np.array(A),lo,hi),integrality=np.ones(len(vars_)),bounds=Bounds(0,np.inf))
print(n,t,kind,'types off',len(offT),'in',len(inT),'->',res.status, res.message)
if res.status==0:
    print({v:int(round(x)) for v,x in zip(vars_,res.x) if round(x)})
