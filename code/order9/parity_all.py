# All 6-row matrices Y (12 cols = M1|M2), entries>=0, each block sums to 3, row square-sum 12,
# all 12 column sums 3. Check: some triple r<s<u has y_r.y_s+y_s.y_u+y_r.y_u odd.
import itertools
comps=[c for c in itertools.product(range(4),repeat=6) if sum(c)==3]
rows=[a+b for a in comps for b in comps if sum(x*x for x in a+b)==12]
print('rows',len(rows))
tot=0; bad=0; xs={}
def dot(a,b): return sum(x*y for x,y in zip(a,b))
def rec(ch,cs,st):
    global tot,bad
    if len(ch)==6:
        if all(c==3 for c in cs):
            tot+=1
            Y=[rows[i] for i in ch]
            x=sum(1 for y in Y if max(y[:6])==3); xs[x]=xs.get(x,0)+1
            if all((dot(Y[a],Y[b])+dot(Y[b],Y[c])+dot(Y[a],Y[c]))%2==0 for a,b,c in itertools.combinations(range(6),3)):
                bad+=1; print('PARITY OK (counterexample):',Y)
        return
    for i in range(st,len(rows)):
        ns=[a+b for a,b in zip(cs,rows[i])]
        if max(ns)<=3: rec(ch+[i],ns,i)
rec([],[0]*12,0)
print('matrices',tot,'x distribution',xs,'passing triangle parity',bad)
