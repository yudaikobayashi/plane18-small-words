# Independent enumeration of the fixed-row block (f|a) classes (o57check).
# Row: 5 fixed-column entries b_j in {0,1} (K = 3 b_j) and 4 block values a_k.
# Necessary conditions (derived by hand): row sum 3*sum(b)+3*sum(a)=18, square sum 9*sum(b^2)+3*sum(a^2)=36,
# distinct fixed rows: 9*b.b' + 3*a.a' = 18.  b in {0,1,2,...} is NOT assumed: we allow b in 0..6, a in 0..6
# and let the equations decide.
# Classes under S5(rows) x S5(fixed cols) x S4(blocks), computed by orbit generation (union of images),
# not by a canonical form.
import itertools, sys
rows = []
for b in itertools.product(range(7), repeat=5):
    for a in itertools.product(range(7), repeat=4):
        if 3*sum(b)+3*sum(a) == 18 and 9*sum(x*x for x in b)+3*sum(x*x for x in a) == 36:
            rows.append(b + a)
print('candidate rows', len(rows), 'max b', max(max(r[:5]) for r in rows), 'max a', max(max(r[5:]) for r in rows))
idx = {r: n for n, r in enumerate(rows)}
def ip(r, s): return 9*sum(r[j]*s[j] for j in range(5)) + 3*sum(r[5+k]*s[5+k] for k in range(4))
N = len(rows)
adj = [[ip(rows[x], rows[y]) == 18 for y in range(N)] for x in range(N)]
assert not any(adj[x][x] for x in range(N))
cliques = []
def ext(c, cand):
    if len(c) == 5: cliques.append(frozenset(c)); return
    for t, y in enumerate(cand):
        ext(c + [y], [z for z in cand[t+1:] if adj[y][z]])
ext([], list(range(N)))
print('5-sets', len(cliques))
colperms = [tuple(pc) + tuple(5 + q for q in pb) for pc in itertools.permutations(range(5)) for pb in itertools.permutations(range(4))]
def img(S, cp):
    return frozenset(idx[tuple(rows[x][cp[c]] for c in range(9))] for x in S)
seen = set(); reps = []
allset = set(cliques)
for S in cliques:
    if S in seen: continue
    orb = {img(S, cp) for cp in colperms}
    assert orb <= allset
    seen |= orb; reps.append((S, len(orb)))
print('classes', len(reps), 'sum of orbit sizes', sum(o for _, o in reps))
def fmt(S):
    return ' '.join(''.join(str(3*v) for v in rows[x][:5]) + ':' + ''.join(map(str, rows[x][5:])) for x in sorted(S, key=lambda x: rows[x]))
with open(sys.argv[1] if len(sys.argv) > 1 else 'my_classes.txt', 'w') as f:
    for S, o in reps: f.write(fmt(S) + '\n')
# compare with agent file: map each agent line to its orbit
if len(sys.argv) > 2:
    ag = []
    for line in open(sys.argv[2]):
        S = []
        for tok in line.split():
            fpart, apart = tok.split(':')
            S.append(idx[tuple(int(c)//3 for c in fpart) + tuple(int(c) for c in apart)])
        ag.append(frozenset(S))
    which = []
    for S in ag:
        assert S in allset, 'agent class not a valid 5-set'
        k = [n for n, (R, _) in enumerate(reps) if S in {img(R, cp) for cp in colperms}]
        which.append(k[0] if k else None)
    print('agent lines', len(ag), 'matched', sum(w is not None for w in which), 'distinct my classes hit', len(set(which)))
