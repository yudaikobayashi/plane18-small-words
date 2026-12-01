# Odd/even set T of size t in a plane of order n: integer feasibility of point-type counts
# with (1) incidence counts and (2) PAIR counts: two lines meet in exactly one point, so for line sizes i<=j
#   sum_P c_i(P)c_j(P) = y_i y_j  (i<j),  sum_P C(c_i(P),2) = C(y_i,2).
# Given y (line-size distribution) these are linear in the type counts.  y is enumerated.
# usage: pairlp.py n t odd|even [maxsize]
import sys, itertools
from math import comb
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
n=int(sys.argv[1]); t=int(sys.argv[2]); kind=sys.argv[3]
maxs=int(sys.argv[4]) if len(sys.argv)>4 else n+1
N=n*n+n+1
sizes=[i for i in range(0,min(n+1,maxs)+1) if (i%2==1 if kind=='odd' else i%2==0)]
def parts(total, maxpart, k):
    def rec(rem, mx, left):
        if rem==0: yield (); return
        if left==0: return
        for p in range(min(mx,rem),0,-1):
            for r in rec(rem-p,p,left-1): yield (p,)+r
    return list(rec(total,maxpart,k))
def types(inT):
    base = 1 if kind=='odd' else (2 if inT else 0)
    tot = (t-1 if inT else t) - (n+1)*(base - (1 if inT else 0))
    # lines through point: sum of (i - [inT]) = t-[inT]; write i = base+2q
    tot = (t-(1 if inT else 0)) - (n+1)*(base-(1 if inT else 0))
    res=[]
    if tot%2 or tot<0: return res
    for p in parts(tot//2,(max(sizes)-base)//2,n+1):
        c={}
        for q in p: c[base+2*q]=c.get(base+2*q,0)+1
        c[base]=c.get(base,0)+(n+1-len(p))
        if all(i in sizes for i in c): res.append(c)
    return res
offT=types(False); inT=types(True)
def ys():
    big=sizes[2:]
    bnd=[comb(t,2)//comb(i,2) if i>=2 else N for i in big]
    s0,s1=sizes[0],sizes[1]
    for v in itertools.product(*[range(b+1) for b in bnd]):
        rN=N-sum(v); rI=t*(n+1)-sum(i*x for i,x in zip(big,v))
        # y0+y1=rN, s0 y0 + s1 y1 = rI
        num=rI-s0*rN
        if num%(s1-s0): continue
        y1=num//(s1-s0); y0=rN-y1
        if y0<0 or y1<0: continue
        y={s0:y0,s1:y1}; y.update(dict(zip(big,v)))
        if sum(comb(i,2)*y[i] for i in sizes)!=comb(t,2): continue
        yield y
def solve(y):
    nz=len(offT); nw=len(inT); nv=nz+nw
    A=[];b=[]
    def add(r,val): A.append(r); b.append(val)
    r=np.zeros(nv); r[:nz]=1; add(r,N-t)
    r=np.zeros(nv); r[nz:]=1; add(r,t)
    allT=offT+inT
    for i in sizes:
        r=np.array([c.get(i,0) for c in allT],float); add(r,(n+1)*y[i])
        r=np.array([c.get(i,0) for c in inT],float); add(np.concatenate([np.zeros(nz),r]),i*y[i])
    for a,i in enumerate(sizes):
        for j in sizes[a:]:
            if i==j: r=np.array([comb(c.get(i,0),2) for c in allT],float); val=comb(y[i],2)
            else: r=np.array([c.get(i,0)*c.get(j,0) for c in allT],float); val=y[i]*y[j]
            add(r,val)
    A=np.array(A)
    res=milp(c=np.zeros(nv),constraints=LinearConstraint(A,b,b),integrality=np.ones(nv),bounds=Bounds(0,np.inf))
    return res
print(n,t,kind,'sizes',sizes,'types off',len(offT),'in',len(inT),flush=True)
cnt=0
for y in ys():
    res=solve(y); cnt+=1
    st={0:'FEAS',2:'INFEAS'}.get(res.status,res.message)
    print('y',{i:y[i] for i in sizes if y[i]},'->',st,flush=True)
    if res.status==0:
        allT=offT+inT
        sol=[(('off' if k<len(offT) else 'in'),allT[k],int(round(x))) for k,x in enumerate(res.x) if round(x)]
        for s in sol: print('   ',s[0],dict(sorted(s[1].items())),s[2])
print('y-vectors',cnt)
