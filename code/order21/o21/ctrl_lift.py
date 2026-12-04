# Positive control for lift7.py (implementation A): PG(2,q) data from pgctrl.py.
# (1) real S forced by units -> must be SAT; (2) free (only fixed rows R / all rows) -> must be SAT,
# and the model must satisfy the plane conditions on R (checked directly here, not via CNF).
import sys, json, os
from lift7 import build, write
from solve7 import run
q = int(sys.argv[1]); mode = sys.argv[2]   # mode: fixed | all
d = json.load(open(f'pg{q}.json')); p, mult, m, pi, K, S = d['p'], d['mult'], d['m'], d['pi'], d['K'], d['S']
R = d['fixed'] if mode == 'fixed' else list(range(m))
for forced in (True, False):
    units = [(i, j, x, x in S[i][j]) for i in R for j in range(m) for x in range(p)] if forced else []
    out, pool = build(p, mult, K, pi, pi, R, units)
    fn = f'ctrl_{q}_{mode}_{int(forced)}.cnf'; write(out, pool, fn)
    st, model, dt = run(fn, 600)
    msg = f'q={q} R={mode} forced={forced} vars={pool.top} clauses={len(out)} -> {st} {dt:.1f}s'
    if st == 'SAT':
        mp = json.load(open(fn + '.map'))
        T = [[set() for _ in range(m)] for _ in range(m)]
        for v, (i, j, x) in mp.items():
            if int(v) in model:
                c = (i, j, x)
                while True:
                    T[c[0]][c[1]].add(c[2]); c = (pi[c[0]], pi[c[1]], mult * c[2] % p)
                    if c == (i, j, x): break
        ok = all(len(T[i][j]) == K[i][j] for i in R for j in range(m))
        for i in R:
            for k in R:
                for h in range(p):
                    c = sum(1 for j in range(m) for x in T[i][j] if (x - h) % p in T[k][j])
                    ok &= c == (d['n'] + 1 if (i == k and h == 0) else 1)
        msg += f' model-check {ok}'
    print(msg, flush=True)
    os.remove(fn); os.remove(fn + '.map')
