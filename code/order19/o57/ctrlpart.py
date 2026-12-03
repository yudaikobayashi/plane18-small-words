# Positive control for partlift.py on PG(2,q) data (pgt_*.json): R = fixed rows (or given), Cs = fixed cols.
# Also checks that the TRUE S satisfies the CNF (assign x-vars from S, unit-propagate via solver with assumptions).
import sys, json
from partlift import build
from pysat.solvers import Solver
for fn in sys.argv[1:]:
    d = json.load(open(fn)); p, mult, K, rp, cp, S = d['p'], d['mult'], d['K'], d['rowperm'], d['colperm'], d['S']
    m = len(K)
    for mode in ('fixedrows', 'fixedcols', 'both', 'orbit0'):
        fr = [i for i in range(m) if rp[i] == i]; fc = [j for j in range(m) if cp[j] == j]
        R, Cs = {'fixedrows': (fr, []), 'fixedcols': ([], fc), 'both': (fr, fc)}.get(mode, (None, None))
        if mode == 'orbit0':
            o = [1]; y = rp[1]
            while y != 1: o.append(y); y = rp[y]
            R, Cs = o, []
        out, pool = build(p, mult, K, rp, cp, R, Cs, norm=False)
        assum = []
        for o, v in pool.obj2id.items():
            if o[0] == 'x': assum.append(v if o[3] in S[o[1]][o[2]] else -v)
        with Solver(name='cadical153', bootstrap_with=out) as s:
            r1 = s.solve(assumptions=assum); r2 = s.solve()
        print(fn, mode, 'R', R, 'Cs', Cs, 'true S consistent', r1, 'SAT', r2)
