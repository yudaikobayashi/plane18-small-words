# K-level "cross" test for f=1 (CP-SAT): rows R = i0 + the 5 line-orbit cycles through the orbit of P,
# columns Cs = j0 + the 5 point-orbit cycles on the orbit of l.  K is t-symmetric (K_{pi i, pi j} = K_ij).
# Known: row i0 = (1; 2,1,1,1,1 on column cycles 0..4; 0), column j0 = (1; 2,1,1,1,1 on row cycles 0..4; 0).
# Exact: rows in R (sum 19, norm 25, pairwise 7 incl. rotations), columns in Cs (same), row i0 . every row = 7,
# column j0 . every column = 7.  Partial (<=): other row/column sums, norms, inner products over the known cells.
import sys
from ortools.sat.python import cp_model
NB = 16; M = 1 + 3 * NB
def build(T, workers=1):
    m = cp_model.CpModel(); C = [2, 1, 1, 1, 1]
    # cell(i, j): rows/cols index 0 = fixed, 1+3b+k cycles
    trip = {}
    def T3(rho, beta):
        if (rho, beta) not in trip:
            trip[(rho, beta)] = [m.NewIntVar(0, 7, f't{rho}_{beta}_{k}') for k in range(3)]
        return trip[(rho, beta)]
    def cell(i, j):
        if i == 0 and j == 0: return 1
        if i == 0:
            b = (j - 1) // 3; return C[b] if b < 5 else 0
        if j == 0:
            b = (i - 1) // 3; return C[b] if b < 5 else 0
        rho, rot = (i - 1) // 3, (i - 1) % 3; beta, k = (j - 1) // 3, (j - 1) % 3
        if rho >= 5 and beta >= 5: return None
        return T3(rho, beta)[(k - rot) % 3]
    rows = [[cell(i, j) for j in range(M)] for i in range(M)]
    R = [0] + list(range(1, 16)); Cs = [0] + list(range(1, 16))
    cache = {}
    def P(x, y):
        if isinstance(x, int) or isinstance(y, int): return x * y
        key = tuple(sorted((x.Index(), y.Index())))
        if key not in cache:
            z = m.NewIntVar(0, 49, f'p{key}'); m.AddMultiplicationEquality(z, [x, y]); cache[key] = z
        return cache[key]
    def known(i, j): return rows[i][j] is not None
    for i in range(M):
        full = i in R
        cols = [j for j in range(M) if known(i, j)]
        s = sum(rows[i][j] for j in cols)
        if full: m.Add(s == 19)
        else: m.Add(s <= 19)
        for k in range(i, M):
            both = [j for j in cols if known(k, j)]
            if not both: continue
            e = sum(P(rows[i][j], rows[k][j]) for j in both)
            tgt = 25 if i == k else 7
            if (i in R and k in R) or i == 0: m.Add(e == tgt)
            else: m.Add(e <= tgt)
    for j in range(M):
        rws = [i for i in range(M) if known(i, j)]
        s = sum(rows[i][j] for i in rws)
        if j in Cs: m.Add(s == 19)
        else: m.Add(s <= 19)
        for j2 in range(j, M):
            both = [i for i in rws if known(i, j2)]
            if not both: continue
            e = sum(P(rows[i][j], rows[i][j2]) for i in both)
            tgt = 25 if j == j2 else 7
            if (j in Cs and j2 in Cs) or j == 0: m.Add(e == tgt)
            else: m.Add(e <= tgt)
    sv = cp_model.CpSolver(); sv.parameters.max_time_in_seconds = T; sv.parameters.num_workers = workers
    return sv.StatusName(sv.Solve(m))
if __name__ == '__main__':
    print('f=1 K-level cross:', build(float(sys.argv[1])), flush=True)
