# K-level (orbit-matrix) feasibility of the f=7 pencil, per fixed-row class (CP-SAT, 1 worker).
# Unknowns: for the 3 line-orbit 3-cycles through P (c = 2,1,1 on column j0):
#   kap[r][j]  (fixed column j = 1..6), and (p,q,r) per column 3-cycle b: row rep has (p,q,r) on (j, pi j, pi^2 j),
#   the other two rows of the cycle have the rotations (r,p,q), (q,r,p).
# Conditions: rows (all 9 cycle rows + 7 fixed rows) have sum 19, norm 25, pairwise inner product 7;
#   column j0 . column j = 7 for every column j (pencil of P covers each point once);
#   partial column inner products / norms / sums over these 16 rows <= the full values (7 / 25 / 19).
import sys
from ortools.sat.python import cp_model
from classes7 import load, NB, F
def check(rows, T=60):
    m = cp_model.CpModel()
    C = [2, 1, 1]
    kap = [[m.NewIntVar(0, 7, f'k{r}_{j}') for j in range(7)] for r in range(3)]
    for r in range(3): m.Add(kap[r][0] == C[r])
    pqr = [[[m.NewIntVar(0, 7, f'b{r}_{b}_{k}') for k in range(3)] for b in range(NB)] for r in range(3)]
    # explicit 16 x 49 matrix of linear expressions (entries are variables or constants)
    full = []
    for i in range(7): full.append([rows[i][j] for j in range(F + 3 * NB)])
    for r in range(3):
        for rot in range(3):
            row = [kap[r][j] for j in range(7)]
            for b in range(NB):
                v = pqr[r][b]; row += [v[(k - rot) % 3] for k in range(3)]
            full.append(row)
    n = len(full); M = len(full[0])
    def prod(a, b, name):
        if isinstance(a, int) and isinstance(b, int): return a * b
        if isinstance(a, int): return a * b
        if isinstance(b, int): return b * a
        z = m.NewIntVar(0, 49, name); m.AddMultiplicationEquality(z, [a, b]); return z
    cache = {}
    def P(a, b):
        if isinstance(a, int) or isinstance(b, int): return prod(a, b, '')
        key = tuple(sorted((a.Index(), b.Index())))
        if key not in cache: cache[key] = prod(a, b, f'p{key}')
        return cache[key]
    for i in range(7, n):
        m.Add(sum(full[i]) == 19)
    for i in range(n):
        for k in range(i, n):
            if i < 7 and k < 7: continue
            m.Add(sum(P(full[i][j], full[k][j]) for j in range(M)) == (25 if i == k else 7))
    for j in range(M):
        for j2 in range(j, M):
            s = sum(P(full[i][j], full[i][j2]) for i in range(n))
            if j == 0: m.Add(s == (25 if j2 == 0 else 7))
            else: m.Add(s <= (25 if j == j2 else 7))
        m.Add(sum(full[i][j] for i in range(n)) <= 19)
    sv = cp_model.CpSolver(); sv.parameters.max_time_in_seconds = T; sv.parameters.num_workers = 1
    st = sv.Solve(m)
    return sv.StatusName(st)
if __name__ == '__main__':
    C = load(); T = float(sys.argv[1]); todo = [int(x) for x in sys.argv[2:]]
    for c in todo:
        print(c, check(C[c], T), flush=True)
