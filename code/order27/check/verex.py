# naive check of example cliques reported by C++ (L=9): rep row + ex rows pairwise
import glob,sys
L,K,T=9,6,3
def dec(c):
    w=[]
    for _ in range(L): w.append(c%K); c//=K
    return w[::-1]
def okB(w): return all(sum(1 for u in range(c,L,3) if w[u]==r)<=2 for c in range(3) for r in range(K))
def C(a,b,d): return sum(a[s][u]==b[s][(u+d)%L] for s in range(2) for u in range(L))
def pairok(a,b): return all(a[s][u]!=b[s][u] for s in range(2) for u in range(L)) and all(C(a,b,d)==T for d in range(1,L))
n=bad=0
for fn in sorted(glob.glob('out/c_*.txt'))[:int(sys.argv[1])]:
    for line in open(fn):
        if line.startswith('#'): continue
        p=line.split(); ex=[t for t in p if t.startswith('ex=')][0][3:]
        rows=[(dec(int(p[1])),dec(int(p[2])))]+[(dec(int(x.split(',')[0])),dec(int(x.split(',')[1]))) for x in ex.split(';') if x]
        ok=all(okB(r[0]) and okB(r[1]) and all(C(r,r,d)==T for d in range(1,L)) for r in rows)
        ok&=all(pairok(rows[i],rows[j]) for i in range(len(rows)) for j in range(i+1,len(rows)))
        n+=1; bad+=not ok
print("examples checked",n,"bad",bad)
