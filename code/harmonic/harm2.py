# Correct form (derived by hand from the multivariate MacWilliams identity, checked below):
# W_{C,f} = (xy)^k Z with Z of degree n-2k, Z o T = (-1)^k Z, and W supported on weights = 0 mod 4.
# Returns basis of possible W (coefficient lists over w=0..n).
import flint
from math import comb
from harm import tmatrix
def space(n,k):
    m=n-2*k
    M=tmatrix(m); s=(-1)**k; h=2**(m//2)
    cols=[w for w in range(m+1) if (w+k)%4==0]
    A=flint.fmpz_mat(m+1,len(cols),[ (M[r][c] - s*h*(1 if r==c else 0)) for r in range(m+1) for c in cols])
    X,nul=A.nullspace()
    out=[]
    for j in range(nul):
        W=[0]*(n+1)
        for i,c in enumerate(cols): W[c+k]=X[i,j]
        out.append(W)
    return out
if __name__=='__main__':
    for n in (8,16,24,32,40,48,56,64,72,112,344):
        print(n,[len(space(n,k)) for k in (0,1,2,3)],flush=True)
