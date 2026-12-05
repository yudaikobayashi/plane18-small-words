import itertools
exec(open('x6.py').read().split("print('B classes'")[0])
for B in sorted(Bs):
    I=[[sum(x*y for x,y in zip(B[a],B[b])) for b in range(6)] for a in range(6)]
    par=all((I[a][b]+I[a][c]+I[b][c])%2==0 for a,b,c in itertools.combinations(range(6),3))
    sj=[]
    for j in range(6):
        R=[a for a in range(6) if B[a][j]]
        sj.append(sum(I[a][b] for a,b in itertools.combinations(R,2)))
    print([ ''.join(map(str,r)) for r in B], 'triangle-parity',par,'s_j',sj)
