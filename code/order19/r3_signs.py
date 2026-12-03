# Stage 2: signs. For each (N,M), choose row signs (a+ of N_p rows are +p) and column signs.
# Check residue types of all rows and columns, and pairwise bound sum minprod <= 18
# for every pair of distinct rows (incl. equal residue rows) and of columns.
import itertools, sys
import numpy as np
pts=[]
for v in itertools.product(range(3),repeat=3):
    if any(v) and [c for c in v if c][0]==1: pts.append(v)
P=13
ev=np.array([[sum(a*b for a,b in zip(l,p))%3 for p in pts] for l in pts])
ALLOWED={(12,0),(12,3),(9,0),(9,3),(9,6),(9,9)}
MP=np.array([[0,0,0],[0,1,2],[0,2,4]])
def typ(v): return (int((v!=0).sum()), int((v==2).sum()))
def splits(cnt):
    return list(itertools.product(*[range(c+1) for c in cnt]))
def ok_lines(R):
    # R: rows x cols residue matrix
    for v in R:
        if typ(v) not in ALLOWED: return False
    n=len(R)
    for i in range(n):
        for k in range(i+1,n):
            if MP[R[i],R[k]].sum()>18: return False
    return True
data=np.load(sys.argv[1])
surv=0
for idx,row in enumerate(data):
    N=row[:P]; M=row[P:]
    sp=[p for p in range(P) if N[p]]; sl=[l for l in range(P) if M[l]]
    found=False
    for cs in splits([M[l] for l in sl]):
        cols=[]
        for l,b in zip(sl,cs):
            cols += [(l,1)]*b + [(l,2)]*(M[l]-b)
        # residues of row +p over these columns
        base={p: np.array([(t*ev[l][p])%3 for (l,t) in cols]) for p in sp}
        # each direction: which signs give allowed types
        okdir={}
        bad=False
        for p in sp:
            o=[s for s in (1,2) if typ((s*base[p])%3) in ALLOWED]
            if not o: bad=True;break
            okdir[p]=o
        if bad: continue
        for rs in itertools.product(*[range(N[p]+1) for p in sp]):
            rows=[]; good=True
            for p,a in zip(sp,rs):
                if a and 1 not in okdir[p]: good=False;break
                if N[p]-a and 2 not in okdir[p]: good=False;break
                rows += [base[p]]*a + [(2*base[p])%3]*(N[p]-a)
            if not good: continue
            R=np.array(rows)
            if ok_lines(R) and ok_lines(R.T):
                found=True; break
        if found: break
    if found:
        surv+=1; print('SURVIVOR',idx,list(N),list(M),flush=True)
print('pairs',len(data),'survivors',surv)
