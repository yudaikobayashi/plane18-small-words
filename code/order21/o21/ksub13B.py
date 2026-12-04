# Subplane type (Fix t = PG(2,3)), K-level pencil test, implementation B (unary CNF via kgenB + CaDiCaL LRAT).
# Rows: 13 fixed line orbits (lines of PG(2,3)) + the 4 line-orbit 3-cycles through the fixed point Q0 (= point 0).
# Columns: 13 fixed point orbits, 12 column 3-cycles.  Fixed rows: incident fixed column = 1, non-incident = 3*theta
# (theta boolean), blocks a in 0..2.  Case s0 = 0: Q0 has no 3 (cycles c = 2,1,1,1); s0 = 1: one 3 (c = 1,1,1,1).
# Cycle rows: kappa on fixed columns (kappa_{rho,Q0} = c_rho, others <= 2), triples on blocks (<= min(4, 7 // c)).
# Symmetry breaking: blocks sorted by the value of fixed row 0 (non-increasing) -- valid (relabel the 12 blocks).
import sys, os
from kpencilB import Enc, write, solve_check
from kgenB import build
from ksub13 import pg23
def model(s0, ncyc=4):
    inc = pg23(); NB = 12; E = Enc()
    C = [2 - s0, 1, 1, 1]
    th = [[None if inc[i][q] else E.entry(('th', i, q), 1) for q in range(13)] for i in range(13)]
    if s0 == 0:
        for i in range(13):
            if th[i][0] is not None: E.cls.append([-th[i][0][0]])
    if ncyc == 0:   # antiflag normalisation (|S2| >= 3, PGL(3,3) transitive on antiflags)
        q0 = next(q for q in range(13) if not inc[0][q]); E.cls.append([th[0][q0][0]])
    a = [[E.entry(('a', i, b), 2) for b in range(NB)] for i in range(13)]
    cells = []
    for i in range(13):
        row = [1 if inc[i][q] else th[i][q] * 3 for q in range(13)]
        for b in range(NB): row += [a[i][b]] * 3
        cells.append(row)
    kap = [[C[r]] + [E.entry(('k', r, q), 2) for q in range(1, 13)] for r in range(4)]
    trip = [[[E.entry(('t', r, b, k), min(4, 7 // C[r])) for k in range(3)] for b in range(NB)] for r in range(4)]
    for r in range(ncyc):
        for rot in range(3):
            row = list(kap[r])
            for b in range(NB): row += [trip[r][b][(k - rot) % 3] for k in range(3)]
            cells.append(row)
    # symmetry breaking on blocks: a_0(b) >= a_0(b+1)
    for b in range(NB - 1):
        for k in range(2): E.cls.append([-a[0][b + 1][k], a[0][b][k]])
    # the pencil of Q0 is complete: all rows with K_{., Q0} > 0 are present -> column Q0 is exact automatically
    # (all its cells are modelled); rows outside are not modelled (None) -- add them as unknown rows so that
    # the generic exactness rule treats the other columns as partial.
    cells.append(([0] if ncyc == 4 else [None]) + [None] * (len(cells[0]) - 1))
    build(E, cells); return E
if __name__ == '__main__':
    os.makedirs('kB', exist_ok=True); s0 = int(sys.argv[1]); T = float(sys.argv[2])
    ncyc = int(sys.argv[3]) if len(sys.argv) > 3 else 4
    E = model(s0, ncyc); fn = f'kB/sub13_{s0}_{ncyc}.cnf'; write(E, fn)
    res, _ = solve_check(fn, T)
    print(f'sub13 K-level pencil (B) s0={s0} ncyc={ncyc}:', E.pool.top, len(E.cls), *res, flush=True)
