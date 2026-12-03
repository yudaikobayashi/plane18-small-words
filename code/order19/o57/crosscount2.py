# Fine cross-check A (CNF) vs C (direct Python, written separately from B) on 2 fixed rows of a class:
# take several row-0 solutions phi0 from A, then count the row-1 completions (A: model enumeration under
# assumptions; C: generate all row-1 candidates and test the pair conditions directly).
# usage: crosscount2.py class nsamples
import sys, itertools, random
from pysat.solvers import Solver
from partlift import build
c, ns = int(sys.argv[1]), int(sys.argv[2])
line = [l.strip() for l in open('fa_classes.txt') if l.strip()][c]
rows = []
for tok in line.split():
    f, a = tok.split(':'); rows.append([int(x) for x in f] + [int(x) for x in a for _ in range(3)])
perm = list(range(5)) + [5 + 3 * k + (q + 1) % 3 for k in range(4) for q in range(3)]
p = 19
K = rows[:2] + [[-1] * 17 for _ in range(15)]
out, pool = build(p, 7, K, perm, perm, range(2), [], norm=False)
X = {o[1:]: v for o, v in pool.obj2id.items() if o[0] == 'x'}
def var(i, j, x):  # representative lookup along the t-orbit
    cur = (i, j, x)
    for _ in range(3):
        if cur in X: return X[cur]
        cur = (cur[0], perm[cur[1]], 7 * cur[2] % p)
    raise KeyError
orbs = []; seen = set()
for x in range(1, p):
    if x not in seen: seen |= {x, 7 * x % p, 49 * x % p}; orbs.append(x)
def rowcands(Krow):
    cols = [j for j in range(17) if Krow[j]]
    res = []
    for choice in itertools.product(cols, repeat=len(orbs)):
        cnt = [0] * 17
        for j in choice:
            col = j
            for _ in range(3): cnt[col] += 1; col = perm[col]
        if cnt != list(Krow): continue
        phi = [None] * p
        for x0, j in zip(orbs, choice):
            x, col = x0, j
            for _ in range(3): phi[x] = col; x = 7 * x % p; col = perm[col]
        if any(sum(1 for x in range(1, p) if (x - d) % p and phi[x] == phi[(x - d) % p]) != 1 for d in range(1, p)): continue
        keys = [(phi[x], phi[y], (x - y) % p) for x in range(1, p) for y in range(1, p) if x != y]
        if len(set(keys)) != len(keys): continue
        res.append(phi)
    return res
def keyset(f): return {(f[x], f[y], (x - y) % p) for x in range(1, p) for y in range(1, p) if x != y}
def pairok(f, g, kf, kg):
    if any(f[x] == g[x] for x in range(1, p)): return False
    for d in range(1, p):
        if sum(1 for x in range(1, p) if (x - d) % p and f[x] == g[(x - d) % p]) != 1: return False
    return not (kf & kg)
R1 = rowcands(rows[1]); K1 = [keyset(g) for g in R1]
print('class', c, 'row1 candidates (C)', len(R1), flush=True)
r1vars = [v for (i, j, x), v in X.items() if i == 1]
with Solver(name='cadical153', bootstrap_with=out) as s:
    rnd = random.Random(1)
    for it in range(ns):
        s.set_phases([v if rnd.random() < 0.5 else -v for v in X.values()])
        if not s.solve(): print('no more row-0 solutions'); break
        mdl = set(l for l in s.get_model() if l > 0)
        phi0 = [None] + [next(j for j in range(17) if rows[0][j] and var(0, j, x) in mdl) for x in range(1, p)]
        ass = [var(0, j, x) if phi0[x] == j else -var(0, j, x) for x in range(1, p) for j in range(17) if rows[0][j]]
        nA = 0
        while s.solve(assumptions=ass):
            m2 = s.get_model(); nA += 1
            s.add_clause([-v if m2[v - 1] > 0 else v for v in r1vars] + [-a for a in ass])
        k0 = keyset(phi0)
        nC = sum(1 for g, kg in zip(R1, K1) if pairok(phi0, g, k0, kg))
        print('phi0', phi0[1:], 'A', nA, 'C', nC, 'match', nA == nC, flush=True)
        s.add_clause([-a for a in ass])
