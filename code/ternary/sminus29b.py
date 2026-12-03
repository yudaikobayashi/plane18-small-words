# Geometric part of the weight-29 proof, checked independently by CP-SAT on the 13 '-' points only.
# Input: the 7 count vectors (t,u,z,r) from enum29.log. Traces on S-: (2,2)->2-block, (0,3)->3, (0,6)->6, (0,9)->9,
# (1,1),(4,1)-> no block. '-' point kinds (from the '-' profiles in enum29.log, restricted to types that occur):
#   i : two blocks from {2,6}, rest 3-blocks;  ii-a: one 9-block, rest 3-blocks;  ii-b: on a (4,1) line, only 3-blocks.
# Linear space on 13 points: every pair in exactly one block.
from ortools.sat.python import cp_model
cases=[(3,1,3,0),(6,1,2,0)]
b=13; R=8
for (t,u,z,r) in cases:
    m=cp_model.CpModel()
    x={}
    for p in range(b):
        for q in range(b):
            if p!=q:
                for l in range(R): x[p,q,l]=m.NewBoolVar('')
                m.AddExactlyOne(x[p,q,l] for l in range(R))
    size={}
    cnt={k:[] for k in (2,3,6,9)}
    kinds=[]
    for p in range(b):
        sz={}
        for l in range(R):
            s=sum(x[p,q,l] for q in range(b) if q!=p)   # other points on the block
            is_={}
            for k in (0,1,2,5,8):
                v=m.NewBoolVar(''); is_[k]=v
                m.Add(s==k).OnlyEnforceIf(v)
            m.AddExactlyOne(is_.values())
            sz[l]=is_
        n2=sum(sz[l][1] for l in range(R)); n3=sum(sz[l][2] for l in range(R))
        n6=sum(sz[l][5] for l in range(R)); n9=sum(sz[l][8] for l in range(R))
        ki,kia,kib=m.NewBoolVar(''),m.NewBoolVar(''),m.NewBoolVar('')
        m.AddExactlyOne([ki,kia,kib])
        m.Add(n2+n6==2).OnlyEnforceIf(ki); m.Add(n9==0).OnlyEnforceIf(ki)
        m.Add(n9==1).OnlyEnforceIf(kia); m.Add(n2+n6==0).OnlyEnforceIf(kia)
        m.Add(n2+n6+n9==0).OnlyEnforceIf(kib)
        kinds.append((ki,kia,kib)); cnt[2].append(n2); cnt[6].append(n6); cnt[9].append(n9)
    m.Add(sum(cnt[2])==2*t); m.Add(sum(cnt[6])==6*z); m.Add(sum(cnt[9])==9*r)
    m.Add(sum(k[2] for k in kinds)==u)
    # collinearity consistency
    for p in range(b):
        for q in range(b):
            for s_ in range(q+1,b):
                if p in (q,s_): continue
                for l in range(R):
                    for l2 in range(R):
                        # if q,s same label at p then p,s same label at q
                        pass
    for p in range(b):
        oth=[q for q in range(b) if q!=p]
        labs=[sum(l*x[p,q,l] for l in range(R)) for q in oth]
        mx=[m.NewIntVar(0,R-1,"") for _ in oth]
        m.Add(labs[0]==0); m.Add(mx[0]==0)
        for i in range(1,len(oth)):
            m.Add(labs[i]<=mx[i-1]+1); m.AddMaxEquality(mx[i],[mx[i-1],labs[i]])
    same={}
    for p in range(b):
        for q in range(b):
            if q==p: continue
            for s_ in range(q+1,b):
                if s_==p: continue
                v=m.NewBoolVar('')
                for l in range(R):
                    m.AddBoolOr([x[p,q,l].Not(),x[p,s_,l].Not(),v])
                    m.AddImplication(v,x[p,q,l]).OnlyEnforceIf(x[p,s_,l])
                same.setdefault(tuple(sorted((p,q,s_))),[]).append(v)
    for vs in same.values():
        for v in vs[1:]: m.Add(vs[0]==v)
    sv=cp_model.CpSolver(); sv.parameters.num_workers=6; sv.parameters.max_time_in_seconds=900
    st=sv.Solve(m)
    print((t,u,z,r),sv.StatusName(st),round(sv.WallTime(),1),flush=True)
# control: STS(13)-like case (all kind ii-b, u=13, t=z=r=0) must be FEASIBLE
