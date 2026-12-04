# Positive control of the K-level pencil tests (CP-SAT as in kpencil*.py, and the unary CNF of kpencilB.py)
# on PG(2,9) with the 7:3 of pgctrl2.py (t fixes one flag; column j0 has cycles c = 2,1; row i0 = (1; 2,1,0,0)).
# Both must be FEASIBLE/SAT.  Also n = 9 data with row i0 changed to an impossible pattern should fail (sanity).
import sys
from ortools.sat.python import cp_model
from kpencilB import Enc, Full, pencil_cnf, write
from solve7 import run
def cpsat(n, row0, C, NB, T=120):
    m = cp_model.CpModel()
    pqr = [[[m.NewIntVar(0, 7, f'b{r}_{b}_{k}') for k in range(3)] for b in range(NB)] for r in range(len(C))]
    full = [row0]
    for r in range(len(C)):
        for rot in range(3):
            row = [C[r]]
            for b in range(NB): v = pqr[r][b]; row += [v[(k - rot) % 3] for k in range(3)]
            full.append(row)
    N = len(full); M = len(row0); cache = {}
    def P(a, b):
        if isinstance(a, int) or isinstance(b, int): return a * b
        key = tuple(sorted((a.Index(), b.Index())))
        if key not in cache:
            z = m.NewIntVar(0, 49, f'p{key}'); m.AddMultiplicationEquality(z, [a, b]); cache[key] = z
        return cache[key]
    for i in range(1, N): m.Add(sum(full[i]) == n + 1)
    for i in range(N):
        for k in range(i, N):
            if k == 0: continue
            m.Add(sum(P(full[i][j], full[k][j]) for j in range(M)) == (n + 7 if i == k else 7))
    for j in range(M):
        for j2 in range(j, M):
            s = sum(P(full[i][j], full[i][j2]) for i in range(N))
            if j == 0: m.Add(s == (n + 7 if j2 == 0 else 7))
            else: m.Add(s <= (n + 7 if j == j2 else 7))
        m.Add(sum(full[i][j] for i in range(N)) <= n + 1)
    sv = cp_model.CpSolver(); sv.parameters.max_time_in_seconds = T; sv.parameters.num_workers = 1
    return sv.StatusName(sv.Solve(m))
def unary(n, row0, C, NB, fn):
    E = Enc()
    trip = [[[E.entry(('t', r, b, k)) for k in range(3)] for b in range(NB)] for r in range(len(C))]
    rows = [row0]
    for r in range(len(C)):
        for rot in range(3):
            row = [C[r]]
            for b in range(NB): row += [trip[r][b][(k - rot) % 3] for k in range(3)]
            rows.append(row)
    f = Full(); f.enc = E; f.rows = rows; pencil_cnf(f, 1, n1=n + 1, nrm=n + 7, ip=7); write(E, fn)
    return run(fn, 300)[0]
if __name__ == '__main__':
    NB = 4; n = 9
    row0 = [1] + [2] * 3 + [1] * 3 + [0] * 6
    print('PG(2,9) control  CP-SAT', cpsat(n, row0, [2, 1], NB), ' unary-CNF', unary(n, row0, [2, 1], NB, 'kB_ctrl9.cnf'))
    # sanity (negative): column j0 cycles (1,1,1) instead of (2,1) violates the column-j0 norm -> must fail
    print('negative sanity  CP-SAT', cpsat(n, row0, [1, 1, 1], NB), ' unary-CNF', unary(n, row0, [1, 1, 1], NB, 'kB_ctrl9n.cnf'))
