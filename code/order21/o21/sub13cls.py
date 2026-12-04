# Second check of step 3 of the subplane-type chain (independent of fa13c.cpp): for each of the 60 (B,c) classes
# (sub13_bc_classes.txt), is there a fixed-row block?  Unary CNF via kgenB (rows exact; columns <= bounds),
# blocks sorted by row-0 value; pysat Cadical195.
import sys
from pysat.solvers import Solver
from kpencilB import Enc
from kgenB import build
from ksub13 import pg23
inc = pg23(); NB = 12
res = []
for n, line in enumerate(open('sub13_bc_classes.txt')):
    c = list(map(int, line.split())); E = Enc()
    a = [[E.entry(('a', i, b), 2) for b in range(NB)] for i in range(13)]
    cells = []
    for i in range(13):
        row = [1 if inc[i][q] else (3 if c[i] == q else 0) for q in range(13)]
        for b in range(NB): row += [a[i][b]] * 3
        cells.append(row)
    for b in range(NB - 1):
        for k in range(2): E.cls.append([-a[0][b + 1][k], a[0][b][k]])
    cells.append([None] * len(cells[0]))
    build(E, cells)
    with Solver(name='cadical195', bootstrap_with=E.cls) as s: r = s.solve()
    res.append(r); print(n, 'SAT' if r else 'UNSAT', flush=True)
print('total SAT', sum(res), 'of', len(res))
