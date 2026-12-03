# Same enumeration as fa.py (fixed-row blocks (f|a) of 19:3-symmetric K, necessary conditions only), with a fast
# numpy canonical form under S5 (rows) x S5 (fixed cols) x S4 (cycle blocks).  Output fa_classes.txt.
import sys, itertools, numpy as np
fr = []
for f in itertools.product((0, 3), repeat=5):
    for a in itertools.product(range(5), repeat=4):
        if sum(f) + 3 * sum(a) == 18 and sum(x * x for x in f) + 3 * sum(x * x for x in a) == 36: fr.append(f + a)
fr = np.array(fr, dtype=np.int64)
G = fr[:, :5] @ fr[:, :5].T + 3 * (fr[:, 5:] @ fr[:, 5:].T)
compat = (G == 18)
perms = np.array([list(pc) + [5 + b for b in pb] for pc in itertools.permutations(range(5)) for pb in itertools.permutations(range(4))])
W = 5 ** np.arange(8, -1, -1)
def canon(rows):
    A = rows[:, perms]                       # (5, 2880, 9)
    codes = np.sort((A * W).sum(axis=2).T, axis=1)   # (2880, 5)
    i = np.lexsort(codes.T[::-1]); return tuple(codes[i[0]])
found = set(); raw = 0
def rec(cands, rows):
    global raw
    if len(rows) == 5:
        raw += 1; found.add(canon(fr[rows])); return
    for t, x in enumerate(cands):
        rec([y for y in cands[t + 1:] if compat[x, y]], rows + [x])
rec(list(range(len(fr))), [])
print('candidates', len(fr), 'raw', raw, 'classes', len(found), flush=True)
def dec(c):
    d = []
    for _ in range(9): d.append(c % 5); c //= 5
    return d[::-1]
with open('fa_classes.txt', 'w') as out:
    for c in sorted(found):
        out.write(' '.join(''.join(map(str, dec(x)[:5])) + ':' + ''.join(map(str, dec(x)[5:])) for x in c) + '\n')
