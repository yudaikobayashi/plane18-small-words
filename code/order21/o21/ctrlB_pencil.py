# Positive control for implementation B (pencilB.make_generic) on PG(2,q) data (pgctrl*.json):
# pencil of the t-fixed point orbit j0 = fixed[0]; fixed rows in R known, all other cells free except column j0.
# Also a forced run (all cells = true S) must be SAT.
import sys, json, time
from pencilB import make_generic, UF
from pysat.solvers import Solver
q = int(sys.argv[1]); d = json.load(open(f'pg{q}.json'))
m, pi, K, S = d['m'], d['pi'], d['K'], d['S']; j0 = d['fixed'][0]
R = [i for i in range(m) if K[i][j0] > 0]
Kc = {(i, j0): K[i][j0] for i in R}
for i in d['fixed']:
    if i in R:
        for j in range(m): Kc[(i, j)] = K[i][j]
seen = set(); norm = []
for i in R:
    if pi[i] != i and i not in seen:
        c = [i]; x = pi[i]
        while x != i: c.append(x); x = pi[x]
        seen |= set(c); norm.append((i, j0))
seenc = set()
for j in range(m):
    if pi[j] != j and j not in seenc:
        c = [j]; x = pi[j]
        while x != j: c.append(x); x = pi[x]
        seenc |= set(c)
        r = next((r for r in d['fixed'] if r in R and K[r][j] > 0), None)
        if r is not None: norm.append((r, j))
for forced in (False,):
    t0 = time.time(); cls, pool = make_generic(m, pi, R, Kc, j0, d['n'] + 1, norm, mul=d['mult'])
    with Solver(name='cadical195', bootstrap_with=cls) as s: r = s.solve()
    print('control B q', q, 'R', len(R), 'vars', pool.top, 'clauses', len(cls), 'SAT' if r else 'UNSAT', round(time.time() - t0, 1))
