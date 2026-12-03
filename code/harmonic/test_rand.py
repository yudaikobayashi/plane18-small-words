# Check the degree-1 harmonic space on random Type II codes (length 32, 40): J_i(w) = #{c: |c|=w, c_i=1} - w A_w/n
import random, itertools, numpy as np, flint
from fractions import Fraction as F
from harm2 import space
def rank2(rows):
    rows=[r for r in rows]; piv=0; R=[]
    for r in rows:
        for b in R:
            if r ^ b < r: r ^= b if (r ^ b) < r else 0
        R.append(r)
    return R
def randII(n,seed):
    rnd=random.Random(seed)
    full=(1<<n)-1
    basis=[full]
    def inspan(v,B):
        # gaussian elimination
        B2=[]
        for b in B:
            for c in B2:
                b=min(b,b^c)
            if b: B2.append(b)
        for c in sorted(B2,reverse=True):
            v=min(v,v^c)
        return v==0
    while len(basis)<n//2:
        v=rnd.getrandbits(n)
        if bin(v).count('1')%4: continue
        if any(bin(v&b).count('1')%2 for b in basis): continue
        if inspan(v,basis): continue
        # need v + span stays doubly even: v.b even for all b and wt v = 0 mod 4 suffices
        basis.append(v)
    return basis
for n,seed in ((32,1),(32,2),(40,3),(40,4)):
    B=randII(n,seed)
    words=[0]
    for b in B: words+= [w^b for w in words]
    words=set(words); assert len(words)==2**(n//2)
    A=[0]*(n+1)
    for w in words: A[bin(w).count('1')]+=1
    sp=space(n,1)

    bad=0; nz=0
    for i in range(n):
        J=[F(0)]*(n+1)
        for w in words:
            s=bin(w).count('1'); J[s]+= ((w>>i)&1) - F(s,n)
        if any(J): nz+=1
        # membership: solve
        Mrows=[list(v) for v in sp]
        aug=flint.fmpq_mat([[flint.fmpq(int(v[r])) for v in sp]+[flint.fmpq(J[r].numerator,J[r].denominator)] for r in range(n+1)])
        r1=flint.fmpq_mat([[flint.fmpq(int(v[r])) for v in sp] for r in range(n+1)]).rank() if sp else 0
        if aug.rank()!=r1: bad+=1
    print(n,seed,'A=',{w:A[w] for w in range(n+1) if A[w]},'coords with J!=0:',nz,'not in space:',bad,flush=True)
