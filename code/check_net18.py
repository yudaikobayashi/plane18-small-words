# Independent check (written by coordinator) of the 4-net(18) type 6^4 relation found in 3g_knet_full.log.
import ast,re
txt=open('net18_solution.txt').read()
L=ast.literal_eval(re.search(r'L= (\[\[.*?\]\])',txt).group(1)); M=ast.literal_eval(re.search(r'M= (\[\[.*?\]\])',txt).group(1))
n=18; R={3,4,5,6,7,8}; C={0,1,2,6,7,8}; X={0,1,2,3,4,5}; Y={3,4,5,6,7,8}
for A in (L,M):
    assert all(sorted(r)==list(range(n)) for r in A)
    assert all(sorted(A[i][j] for i in range(n))==list(range(n)) for j in range(n))
assert len({(L[i][j],M[i][j]) for i in range(n) for j in range(n)})==n*n
cnt={}
for i in range(n):
    for j in range(n):
        c=(i in R)+(j in C)+(L[i][j] in X)+(M[i][j] in Y); cnt[c]=cnt.get(c,0)+1
print('cover counts',cnt)
assert set(cnt)<= {0,2}
print('OK: two orthogonal Latin squares of order 18, 6 chosen lines per class, every cell covered 0 or 2 times')
# block compatibility with blocks {3k,3k+1,3k+2}
B=lambda x:x//3
for name,A in (('L',L),('M',M)):
    ok=all(len({B(A[i][j]) for i in range(3*a,3*a+3) for j in range(3*b,3*b+3)})==1 for a in range(6) for b in range(6))
    print(name,'compatible with consecutive 3-blocks:',ok)
import itertools
for d in (2,3):
    hits=0
    for ra in itertools.combinations(range(1,n),d-1):
        rb=(0,)+ra
        for ca in itertools.combinations(range(1,n),d-1):
            cb=(0,)+ca
            if len({L[i][j] for i in rb for j in cb})==d and len({M[i][j] for i in rb for j in cb})==d: hits+=1
    print('d',d,'common sub-blocks through (0,0):',hits)
for ra in itertools.combinations(range(1,n),2):
    rb=(0,)+ra
    for ca in itertools.combinations(range(1,n),2):
        cb=(0,)+ca
        if len({L[i][j] for i in rb for j in cb})==3 and len({M[i][j] for i in rb for j in cb})==3:
            print('block rows',rb,'cols',cb)
            for name,A in (('L',L),('M',M)):
                colkey={c:frozenset(A[i][c] for i in rb) for c in range(n)}
                rowkey={r:frozenset(A[r][j] for j in cb) for r in range(n)}
                cg={};rg={}
                for c,k in colkey.items(): cg.setdefault(k,[]).append(c)
                for r,k in rowkey.items(): rg.setdefault(k,[]).append(r)
                print(name,'col groups sizes',sorted(len(v) for v in cg.values()),'row groups',sorted(len(v) for v in rg.values()))
rb=(0,1,2); cb=(0,1,2); parts={}
for name,A in (('L',L),('M',M)):
    cg={};rg={}
    for c in range(n): cg.setdefault(frozenset(A[i][c] for i in rb),[]).append(c)
    for r in range(n): rg.setdefault(frozenset(A[r][j] for j in cb),[]).append(r)
    rows=sorted(map(tuple,rg.values())); cols=sorted(map(tuple,cg.values()))
    full=all(len({A[i][j] for i in R3 for j in C3})==3 for R3 in rows for C3 in cols)
    parts[name]=(rows,cols); print(name,'rows',rows,'cols',cols,'fully compatible',full)
print('same row/col partitions for L and M:',parts['L']==parts['M'])
