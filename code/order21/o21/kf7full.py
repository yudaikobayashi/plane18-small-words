# K-level pencil test for f=7 WITHOUT the class enumeration (CP-SAT): the fixed-row block is variable too.
# Rows: i0 (0), fixed lines 1..6 through P, and the 3 line-orbit cycles through P (c = 2,1,1 on column j0).
# Fixed part (columns 0..6): row 0 all 1, column 0 all 1, rows/cols 1..6: 0 or 3, at most one 3 per row/column.
# Blocks: a_i(b) in {0,1,2} for fixed rows (14 blocks); cycles: kappa on fixed columns, (p,q,r) on blocks.
# Conditions exactly as kpencil.py plus the fixed rows' own conditions (sum 19, norm 25, products 7).
# Symmetry breaking: (i) block keys sum_i a_i(b) 3^(6-i) non-increasing; (ii) B rows put their 3 into
# columns 1,2,... in increasing row order (relabelling of the fixed columns 1..6).
import sys
from ortools.sat.python import cp_model
NB = 14; F = 7
def build(T, workers=1):
    m = cp_model.CpModel()
    th = [[m.NewBoolVar(f'th{i}_{j}') for j in range(F)] for i in range(F)]
    for i in range(F):
        for j in range(F):
            if i == 0 or j == 0: m.Add(th[i][j] == 0)
        m.Add(sum(th[i]) <= 1)
    for j in range(F): m.Add(sum(th[i][j] for i in range(F)) <= 1)
    # canonical labelling of the 3-columns: the k-th B row (in row order) uses column k
    isB = [sum(th[i]) for i in range(F)]
    for i in range(1, F):
        nb_before = sum(isB[k] for k in range(1, i))
        for j in range(1, F):
            # th[i][j] -> j == nb_before + 1
            m.Add(nb_before + 1 == j).OnlyEnforceIf(th[i][j])
    a = [[m.NewIntVar(0, 2, f'a{i}_{b}') for b in range(NB)] for i in range(F)]
    rows = []
    for i in range(F):
        row = [1 if (i == 0 or j == 0) else 3 * th[i][j] for j in range(F)]
        for b in range(NB): row += [a[i][b]] * 3
        rows.append(row)
    C = [2, 1, 1]
    kap = [[C[r]] + [m.NewIntVar(0, 7, f'k{r}_{j}') for j in range(1, F)] for r in range(3)]
    trip = [[[m.NewIntVar(0, 7, f't{r}_{b}_{k}') for k in range(3)] for b in range(NB)] for r in range(3)]
    for r in range(3):
        for rot in range(3):
            row = list(kap[r])
            for b in range(NB): row += [trip[r][b][(k - rot) % 3] for k in range(3)]
            rows.append(row)
    N = len(rows); M = len(rows[0]); cache = {}
    def P(x, y):
        if isinstance(x, int) or isinstance(y, int): return x * y
        if isinstance(x, cp_model.IntVar) and isinstance(y, cp_model.IntVar):
            key = tuple(sorted((x.Index(), y.Index())))
            if key not in cache:
                z = m.NewIntVar(0, 49, f'p{key}'); m.AddMultiplicationEquality(z, [x, y]); cache[key] = z
            return cache[key]
        z = m.NewIntVar(0, 49, ''); m.AddMultiplicationEquality(z, [x, y]); return z
    for i in range(N):
        m.Add(sum(rows[i]) == 19)
        for k in range(i, N):
            m.Add(sum(P(rows[i][j], rows[k][j]) for j in range(M)) == (25 if i == k else 7))
    for j in range(M):
        for j2 in range(j, M):
            s = sum(P(rows[i][j], rows[i][j2]) for i in range(N))
            if j == 0: m.Add(s == (25 if j2 == 0 else 7))
            else: m.Add(s <= (25 if j == j2 else 7))
        m.Add(sum(rows[i][j] for i in range(N)) <= 19)
    keys = [sum(a[i][b] * 3 ** (F - 1 - i) for i in range(F)) for b in range(NB)]
    for b in range(NB - 1): m.Add(keys[b] >= keys[b + 1])
    sv = cp_model.CpSolver(); sv.parameters.max_time_in_seconds = T; sv.parameters.num_workers = workers
    return sv.StatusName(sv.Solve(m))
if __name__ == '__main__':
    print('f=7 K-level pencil, no class split:', build(float(sys.argv[1]), int(sys.argv[2]) if len(sys.argv) > 2 else 1), flush=True)
