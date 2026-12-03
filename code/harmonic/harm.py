# Harmonic weight enumerators of Type II codes (Bachoc): W_{C,f}(x,y)=sum_c f(c) x^{n-|c|} y^{|c|},
# f harmonic of degree k  =>  W o T = (-1)^k W, T(x,y)=((x+y)/sqrt2,(x-y)/sqrt2); support on |c| = 0 mod 4.
# space(n,k): basis (exact) of such coefficient vectors (indexed by w = 0,4,...,n).
import flint
from math import comb
def tmatrix(n):
    # integer matrix M'[w'][w] = coeff of y^{w'} in (x+y)^{n-w}(x-y)^w  ( = 2^{n/2} * T )
    M=[[0]*(n+1) for _ in range(n+1)]
    for w in range(n+1):
        a=[comb(n-w,j) for j in range(n-w+1)]
        b=[comb(w,j)*(-1)**j for j in range(w+1)]
        for i,ai in enumerate(a):
            for j,bj in enumerate(b):
                M[i+j][w]+=ai*bj
    return M
def space(n,k):
    M=tmatrix(n); s=(-1)**k; h=2**(n//2)
    cols=list(range(0,n+1,4))
    A=flint.fmpz_mat(n+1,len(cols),[ (M[r][c] - s*h*(1 if r==c else 0)) for r in range(n+1) for c in cols])
    X,nul=A.nullspace()
    basis=[[X[i,j] for i in range(len(cols))] for j in range(nul)]
    return cols,basis
if __name__=='__main__':
    for n in (8,24,32,48):
        for k in (0,1,2):
            print(n,k,len(space(n,k)[1]))
