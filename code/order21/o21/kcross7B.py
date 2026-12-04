# f=7 K-level "cross" test per fixed-row class, implementation B (unary CNF via kgenB + CaDiCaL LRAT).
# Modelled cells: all 7 fixed rows (class X, constants); all fixed columns over all row cycles (kappa, unknown);
# the 3 pencil row cycles (c = 2,1,1 on j0; row cycles 0,1,2) on all blocks; all row cycles on the blocks 0,1,2
# (the column cycles meeting l: a0 = 2,1,1).  Others unknown.  Exactness by the generic rule of kgenB
# (rows/columns that are fully modelled are exact: fixed rows, pencil rows, fixed columns, blocks 0..2; column j0
# and row i0 are exact against everything).
# Bounds: fixed columns over row cycles: kappa <= 2; triples <= 4 (norm 25 with a nonzero fixed entry); else <= 7.
import sys, os
from kpencilB import Enc, write, solve_check
from kgenB import build
from classes7 import load, NB, F
M = F + 3 * NB
def model(Xr):
    E = Enc(); C = [2, 1, 1] + [0] * (NB - 3)
    kap = {}; trip = {}
    def K(r, j):
        if (r, j) not in kap:
            kap[(r, j)] = C[r] if j == 0 else E.entry(('k', r, j), 2 if C[r] else 4)
        return kap[(r, j)]
    def T(r, b):
        if (r, b) not in trip:
            ub = 4
            if C[r]: ub = min(ub, (7 - sum(Xr[i][F + 3 * b] for i in range(7))) // C[r])
            trip[(r, b)] = [E.entry(('t', r, b, k), ub) for k in range(3)]
        return trip[(r, b)]
    cells = [list(Xr[i]) for i in range(7)]
    for r in range(NB):
        for rot in range(3):
            row = [K(r, j) for j in range(F)]
            for b in range(NB):
                if r < 3 or b < 3: row += [T(r, b)[(k - rot) % 3] for k in range(3)]
                else: row += [None] * 3
            cells.append(row)
    build(E, cells); return E
if __name__ == '__main__':
    os.makedirs('kB', exist_ok=True)
    C = load(); T = float(sys.argv[1]); todo = [int(x) for x in sys.argv[2:]]
    donef = 'kX_done.txt'
    for c in todo:
        done = {int(l.split()[0]) for l in open(donef)} if os.path.exists(donef) else set()
        if c in done: continue
        E = model(C[c]); fn = f'kB/x{c}.cnf'; write(E, fn)
        res, _ = solve_check(fn, T)
        line = ' '.join([str(c), f'vars={E.pool.top}', f'clauses={len(E.cls)}'] + res)
        if res[0] != 'UNKNOWN': os.remove(fn)
        open(donef, 'a').write(line + '\n'); print(line, flush=True)
