# Forced positive control: the true S of PG(2,q) (pencil rows of the t-fixed point orbit) must satisfy
# both pencil encodings (A: pencilG/lift7.build3, B: pencilB.make_generic).  The gauge units are dropped
# (the true S need not be gauge-normalised); all S-cells of the pencil rows are fixed by units.
import sys, json, time
from lift7 import build3
from pencilB import make_generic
from pysat.solvers import Solver
from pysat.formula import IDPool
q = int(sys.argv[1]); d = json.load(open(f'pg{q}.json'))
m, pi, K, S, p, mult, n = d['m'], d['pi'], d['K'], d['S'], d['p'], d['mult'], d['n']
j0 = d['fixed'][0]; R = [i for i in range(m) if K[i][j0] > 0]
# A
KA = [[None] * m for _ in range(m)]
for i in R:
    KA[i][j0] = K[i][j0]
    if i in d['fixed']: KA[i] = list(K[i])
units = [(i, j, x, x in S[i][j]) for i in R for j in range(m) for x in range(p)]
out, pool = build3(p, mult, KA, pi, pi, R, fullcols=[j0], rowsum=n + 1, units=units)
with Solver(name='cadical195', bootstrap_with=out) as s: ra = s.solve()
# B
Kc = {(i, j0): K[i][j0] for i in R}
for i in d['fixed']:
    if i in R:
        for j in range(m): Kc[(i, j)] = K[i][j]
cls, poolB = make_generic(m, pi, R, Kc, j0, n + 1, [], mul=mult)
# force y(i,j,g) = [g in S_ij] through the 'y' ids
ids = {k: v for k, v in poolB.obj2id.items() if isinstance(k, tuple) and k and k[0] == 'y'}
forced = [[v if k[3] in S[k[1]][k[2]] else -v] for k, v in ids.items()]
with Solver(name='cadical195', bootstrap_with=cls + forced) as s: rb = s.solve()
print('forced control q', q, 'R', len(R), 'A', 'SAT' if ra else 'UNSAT', 'B', 'SAT' if rb else 'UNSAT', 'B-forced-vars', len(forced))
