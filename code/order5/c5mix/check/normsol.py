import sys
def load(fn):
    S=set()
    for l in open(fn):
        if not l.strip(): continue
        parts=[x.strip() for x in l.strip().split('|') if x.strip()]
        n=parts[0]; rows=parts[1:]
        S.add((n,tuple(rows[:3])+tuple(sorted(rows[3:]))))
    return S
a,b=load(sys.argv[1]),load(sys.argv[2])
print(len(a),len(b),'equal' if a==b else 'DIFFER')
