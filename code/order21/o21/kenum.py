# Count K-level pencil solutions (f=7, implementation-B model) for a class by enumeration with blocking clauses
# on the entry variables (kappa, triples).  usage: kenum.py class cap
import sys
from pysat.solvers import Solver
from kpencilB import f7_model
from classes7 import load
c = int(sys.argv[1]); cap = int(sys.argv[2])
E = f7_model(load()[c])
ent = [v for k, v in E.pool.obj2id.items() if isinstance(k, tuple) and len(k) == 2 and isinstance(k[0], tuple) and k[0][0] in ('k', 't')]
n = 0; sols = []
with Solver(name='cadical195', bootstrap_with=E.cls) as s:
    while n < cap and s.solve():
        m = set(x for x in s.get_model() if x > 0)
        s.add_clause([-v if v in m else v for v in ent]); n += 1
        sols.append(sorted(v for v in ent if v in m))
print('class', c, 'K-solutions', n, '(cap %d)' % cap)
