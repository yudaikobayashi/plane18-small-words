# Refined counting ILP for a weight-24 even set S (n=18) with LABELLED big lines (4- and 6-lines).
# Off-S point type = (I, c): I = set of big lines through P (pairwise disjoint inside S), c = #2-lines; 0-lines = 19-|I|-c.
# Constraints: line incidences, every pair of lines meets once (big-big, big-2, big-0, 2-2, 2-0, 0-0).
import sys, itertools
from math import comb
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
import os
n=int(os.environ.get("PLANE_N","18")); NPT=n*n+n+1
def build(big, npts=24, extra=None, verbose=False):
    # big: list of frozensets (subsets of range(npts)); S points not on big lines in pairs are covered by 2-lines
    m=len(big)
    x2=comb(npts,2)-sum(comb(len(B),2) for B in big)
    lines_meeting=x2+m
    x0=NPT-lines_meeting
    # 2-lines through s
    t2=[npts-1-sum(len(B)-1 for B in big if s in B) for s in range(npts)]
    disj=[[not (big[i]&big[j]) for j in range(m)] for i in range(m)]
    types=[]
    import networkx as nx
    def matchable(I):
        U=[s for s in range(npts) if not any(s in big[j] for j in I)]
        G=nx.Graph(); G.add_nodes_from(U)
        for a in range(len(U)):
            for b2 in range(a+1,len(U)):
                if not any(U[a] in B and U[b2] in B for B in big): G.add_edge(U[a],U[b2])
        return len(nx.max_weight_matching(G,maxcardinality=True))*2==len(U)
    def rec(start,I,size):
        rem=npts-size
        if rem%2==0:
            c=rem//2
            if len(I)+c<=n+1 and matchable(I): types.append((tuple(I),c))
        for j in range(start,m):
            if all(disj[j][k] for k in I) and size+len(big[j])<=npts:
                rec(j+1,I+[j],size+len(big[j]))
    rec(0,[],0)
    nv=len(types); A=[];b=[];names=[]
    def add(r,val,name): A.append(np.array(r,float)); b.append(val); names.append(name)
    add([1]*nv,NPT-npts,'count')
    zero=lambda ty: n+1-len(ty[0])-ty[1]
    for i in range(m):
        add([1 if i in ty[0] else 0 for ty in types], n+1-len(big[i]),'on big %d'%i)
        add([ty[1] if i in ty[0] else 0 for ty in types], x2-sum(t2[s] for s in big[i]),'big%d x 2'%i)
        add([zero(ty) if i in ty[0] else 0 for ty in types], x0,'big%d x 0'%i)
        for j in range(i+1,m):
            if disj[i][j]: add([1 if (i in ty[0] and j in ty[0]) else 0 for ty in types],1,'big %d %d'%(i,j))
    add([ty[1] for ty in types],(n+1-2)*x2,'2 inc')
    add([zero(ty) for ty in types],(n+1)*x0,'0 inc')
    add([comb(ty[1],2) for ty in types],comb(x2,2)-sum(comb(v,2) for v in t2),'2x2')
    add([ty[1]*zero(ty) for ty in types],x2*x0,'2x0')
    add([comb(zero(ty),2) for ty in types],comb(x0,2),'0x0')
    if extra: extra(types,add)
    A=np.array(A)
    res=milp(c=np.zeros(nv),constraints=LinearConstraint(A,b,b),integrality=np.ones(nv),bounds=Bounds(0,np.inf))
    return res,types
def show(res,types):
    if res.status!=0: print('  ',{2:'INFEASIBLE'}.get(res.status,res.message)); return
    print('   FEASIBLE')
    for ty,x in zip(types,res.x):
        if round(x): print('     I=',ty[0],'c=',ty[1],'x',int(round(x)))
