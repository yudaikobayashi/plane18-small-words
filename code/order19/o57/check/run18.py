# Run the fixed-row sub-problem for the 49 classes (my_classes.txt) with p=19, k=7.  Usage: run18.py idx...
import sys, time
from pysat.solvers import Solver
from fixsub import build
lines = open('my_classes.txt').read().split('\n')
lines = [l for l in lines if l.strip()]
solver = sys.argv[1]
for a in sys.argv[2:]:
    n = int(a)
    rows = []
    for tok in lines[n].split():
        f, b = tok.split(':')
        rows.append([int(c) for c in f] + [int(c) for c in b])
    t0 = time.time()
    cl, pool, mem, cols = build(19, 7, 5, [1]*5 + [3]*4, rows)
    with Solver(name=solver, bootstrap_with=cl) as s:
        r = s.solve()
    with open(f'res18_{solver}.txt', 'a') as out:
        out.write(f'{n} {"SAT" if r else "UNSAT"} {time.time()-t0:.1f} vars={pool.top} clauses={len(cl)}\n')
    print(n, r, time.time() - t0, flush=True)
