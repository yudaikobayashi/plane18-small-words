# K-level pencil for f=1 (CP-SAT): rows i0 (known) + 5 line-orbit 3-cycles through P (c = 2,1,1,1,1 on j0).
# Column order: 0 = j0, 1+3b+k (b = 0..15).  Row i0 = (1; blocks 2,1,1,1,1,0,...).
# Same conditions as kpencil.py.  Optional symmetry breaking: none (the answer FEASIBLE/INFEASIBLE is what matters).
import sys
from ortools.sat.python import cp_model
NB = 16
def check(T, workers=1):
    m = cp_model.CpModel()
    C = [2, 1, 1, 1, 1]
    row0 = [1] + [v for b in range(NB) for v in [(2 if b == 0 else 1 if b < 5 else 0)] * 3]
    pqr = [[[m.NewIntVar(0, 7, f'b{r}_{b}_{k}') for k in range(3)] for b in range(NB)] for r in range(5)]
    full = [row0]
    for r in range(5):
        for rot in range(3):
            row = [C[r]]
            for b in range(NB):
                v = pqr[r][b]; row += [v[(k - rot) % 3] for k in range(3)]
            full.append(row)
    n = len(full); M = len(row0)
    cache = {}
    def P(a, b):
        if isinstance(a, int) or isinstance(b, int): return a * b
        key = tuple(sorted((a.Index(), b.Index())))
        if key not in cache:
            z = m.NewIntVar(0, 49, f'p{key}'); m.AddMultiplicationEquality(z, [a, b]); cache[key] = z
        return cache[key]
    for i in range(1, n): m.Add(sum(full[i]) == 19)
    for i in range(n):
        for k in range(i, n):
            if i == 0 and k == 0: continue
            m.Add(sum(P(full[i][j], full[k][j]) for j in range(M)) == (25 if i == k else 7))
    for j in range(M):
        for j2 in range(j, M):
            s = sum(P(full[i][j], full[i][j2]) for i in range(n))
            if j == 0: m.Add(s == (25 if j2 == 0 else 7))
            else: m.Add(s <= (25 if j == j2 else 7))
        m.Add(sum(full[i][j] for i in range(n)) <= 19)
    sv = cp_model.CpSolver(); sv.parameters.max_time_in_seconds = T; sv.parameters.num_workers = workers
    st = sv.Solve(m); return sv.StatusName(st)
if __name__ == '__main__':
    print('f=1 K-level pencil:', check(float(sys.argv[1])))
