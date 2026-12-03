# Independent check of q7rank solutions: Gram conditions (rows and columns) and rank of N over F729.
# usage: python checksol.py infile solfile
import sys, itertools
lines = open(sys.argv[1]).read().split()
m, n, t, cap = map(int, lines[:4]); K = [[int(c) for c in r] for r in lines[4:4 + m]]
def nu(x): return tuple((x[c] - x[6]) % 3 for c in range(6))
def fmul(a, b):
    r7 = [0] * 7
    for i in range(6):
        for j in range(6): r7[(i + j) % 7] += a[i] * b[j]
    return tuple((r7[c] - r7[6]) % 3 for c in range(6))
INV = {}
for a in itertools.product(range(3), repeat=6):
    if any(a):
        for b in itertools.product(range(3), repeat=6):
            if fmul(a, b) == (1, 0, 0, 0, 0, 0): INV[a] = b; break
def rank(Mx):
    Mx = [list(r) for r in Mx]; rk = 0; Z = (0,) * 6
    for c in range(len(Mx[0])):
        pr = next((r for r in range(rk, len(Mx)) if Mx[r][c] != Z), None)
        if pr is None: continue
        Mx[rk], Mx[pr] = Mx[pr], Mx[rk]; iv = INV[Mx[rk][c]]; Mx[rk] = [fmul(iv, x) for x in Mx[rk]]
        for r in range(len(Mx)):
            if r != rk and Mx[r][c] != Z:
                f = Mx[r][c]; Mx[r] = [tuple((u - v) % 3 for u, v in zip(x, fmul(f, y))) for x, y in zip(Mx[r], Mx[rk])]
        rk += 1
    return rk
corr = lambda a, b, d: sum(a[c] * b[(c + d) % 7] for c in range(7))
from collections import Counter
ranks = Counter(); bad = 0
for line in open(sys.argv[2]):
    if not line.startswith('SOL'): continue
    rows = [r.split() for r in line[3:].split('|')[1:]]
    X = [[[int(ch) for ch in b] for b in r] for r in rows]
    ok = all(sum(X[i][j]) == K[i][j] for i in range(m) for j in range(m))
    for i in range(m):
        for k in range(m):
            for d in range(7):
                tg = t + (n if i == k and d == 0 else 0)
                ok &= sum(corr(X[i][j], X[k][j], d) for j in range(m)) == tg
                ok &= sum(corr(X[j][i], X[j][k], d) for j in range(m)) == tg
    if not ok: bad += 1
    ranks[rank([[nu(X[i][j]) for j in range(m)] for i in range(m)])] += 1
print('solutions', sum(ranks.values()), 'bad', bad, 'rank distribution', dict(ranks))
