# Cross-check of the two implementations: count ALL solutions (no multiplier normalisation) of the
# fixed-row subproblem restricted to the first r fixed rows of a class, with A (CNF + model enumeration)
# and with B (fixrows.exe, norm off).  usage: crosscount.py class r [cap]
import sys, subprocess
from pysat.solvers import Solver
from partlift import build
c, r = int(sys.argv[1]), int(sys.argv[2]); cap = int(sys.argv[3]) if len(sys.argv) > 3 else 200000
line = [l.strip() for l in open('fa_classes.txt') if l.strip()][c]
rows = []
for tok in line.split():
    f, a = tok.split(':'); rows.append([int(x) for x in f] + [int(x) for x in a for _ in range(3)])
perm = list(range(5)) + [5 + 3 * k + (q + 1) % 3 for k in range(4) for q in range(3)]
K = rows[:r] + [[-1] * 17 for _ in range(17 - r)]
out, pool = build(19, 7, K, perm, perm, range(r), [], norm=False)
xs = [v for o, v in pool.obj2id.items() if o[0] == 'x']
n = 0
with Solver(name='cadical153', bootstrap_with=out) as s:
    while n < cap and s.solve():
        mdl = s.get_model(); n += 1
        s.add_clause([-v if mdl[v - 1] > 0 else v for v in xs])
inp = '19 7 17\n' + ' '.join(map(str, perm)) + f'\n{r}\n' + '\n'.join(' '.join(map(str, x)) for x in rows[:r]) + '\n'
b = subprocess.run(['./fixrows.exe', str(cap), '0'], input=inp, capture_output=True, text=True).stdout.strip()
print('class', c, 'rows', r, 'A count', n, '| B', b, flush=True)
