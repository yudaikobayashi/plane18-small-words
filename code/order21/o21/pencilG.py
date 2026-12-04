# Generic "pencil" subproblem (implementation A): rows R = all line orbits meeting the t-fixed point orbit j0
# (i.e. all lines through the tau-orbit of the t-fixed point P).  Known cells: K_{i,j0} for i in R and the full
# rows listed in `known_rows`; everything else free.  Exact: all row pairs in R over all columns, column pairs
# (j0, j) (pencil of P covers every point once); other column pairs <= 1; row sums n+1.
# Normalisation: row-cycle gauge (0 in S_{rep, j0}); column-cycle gauge via the first known row with K>0 there;
# optional multiplier unit.
import sys, json, os
from lift7 import build3, write
from solve7 import run

def cycles(pi):
    seen = set(); cyc = []
    for r in range(len(pi)):
        if r in seen: continue
        c = [r]; seen.add(r); x = pi[r]
        while x != r: c.append(x); seen.add(x); x = pi[x]
        cyc.append(c)
    return cyc

def pencil_problem(p, mult, pi, colj0, n, j0, known_rows, multunit=None):
    """colj0[i] = K_{i,j0} for all rows i; known_rows: dict i -> full K row."""
    m = len(pi); R = [i for i in range(m) if colj0[i] > 0]
    K = [[None] * m for _ in range(m)]
    for i in R:
        K[i][j0] = colj0[i]
        if i in known_rows: K[i] = list(known_rows[i])
    u = []
    for c in cycles(pi):
        if len(c) > 1 and c[0] in R and c[0] not in known_rows: u.append((c[0], j0, 0, True))
    for c in cycles(pi):
        if len(c) == 1: continue
        j = c[0]
        r = next((r for r in sorted(known_rows) if known_rows[r][j] > 0), None)
        if r is not None: u.append((r, j, 0, True))
    if multunit: u.append(multunit)
    out, pool = build3(p, mult, K, pi, pi, R, fullcols=[j0], rowsum=n + 1, units=u)
    return out, pool, R, K

if __name__ == '__main__':
    # control: python pencilG.py pg9.json [T]
    d = json.load(open(sys.argv[1])); T = float(sys.argv[2]) if len(sys.argv) > 2 else 600
    j0 = d['fixed'][0]; K = d['K']; m = d['m']
    colj0 = [K[i][j0] for i in range(m)]
    known = {i: K[i] for i in d['fixed'] if K[i][j0] > 0}
    out, pool, R, _ = pencil_problem(d['p'], d['mult'], d['pi'], colj0, d['n'], j0, known)
    fn = f"ctrl_pencil_{d['q']}.cnf"; write(out, pool, fn)
    st, model, dt = run(fn, T)
    print('control q', d['q'], 'R', len(R), 'vars', pool.top, 'clauses', len(out), st, round(dt, 1))
