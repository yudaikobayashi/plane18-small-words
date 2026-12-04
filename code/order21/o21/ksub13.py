# K-level test for t of subplane type (Fix t = PG(2,3), f = 13), CP-SAT.
# Rows: 13 fixed line orbits (lines of PG(2,3)) + the 4 line-orbit 3-cycles through the fixed point Q0 (= point 0)
# (column Q0 over cycles is (2,1,1,1) if Q0 has no 3 among fixed rows, (1,1,1,1) if it has one -- o21.md H5).
# Columns: 13 fixed point orbits + 12 column 3-cycles (value a on fixed rows; (p,q,r) rotated on cycle rows).
# Fixed rows: incident fixed columns = 1, non-incident = 0 or 3 (at most one 3 per row and per column), blocks a in 0..2.
# Conditions: all row sums 19 / norms 25 / inner products 7 among these 25 rows; column Q0 . every column exact;
# other column inner products / norms / sums <= 7 / 25 / 19.  Symmetry breaking: block keys (fixed-row values in
# base 3) non-increasing.
import sys
from ortools.sat.python import cp_model
def pg23():
    pts = []
    for x in range(3):
        for y in range(3):
            for z in range(3):
                v = (x, y, z); f = next((k for k in range(3) if v[k]), None)
                if f is not None and v[f] == 1: pts.append(v)
    inc = [[sum(a * b for a, b in zip(L, Pt)) % 3 == 0 for Pt in pts] for L in pts]
    return inc
def model(T, workers=1, s0=None):
    inc = pg23(); NB = 12; m = cp_model.CpModel()
    # fixed rows
    three = [[m.NewBoolVar(f'th{i}_{q}') if not inc[i][q] else None for q in range(13)] for i in range(13)]
    for i in range(13): m.Add(sum(v for v in three[i] if v is not None) <= 1)
    for q in range(13): m.Add(sum(three[i][q] for i in range(13) if three[i][q] is not None) <= 1)
    a = [[m.NewIntVar(0, 2, f'a{i}_{b}') for b in range(NB)] for i in range(13)]
    rows = []
    for i in range(13):
        row = [1 if inc[i][q] else 3 * three[i][q] for q in range(13)]
        for b in range(NB): row += [a[i][b]] * 3
        rows.append(row)
    sQ0 = m.NewBoolVar('sQ0'); m.Add(sum(three[i][0] for i in range(13) if three[i][0] is not None) == sQ0)
    if s0 is not None: m.Add(sQ0 == s0)
    C = [2 - s0 if s0 is not None else None, 1, 1, 1]
    c0 = m.NewIntVar(1, 2, 'c0'); m.Add(c0 == 2 - sQ0)
    kap = [[m.NewIntVar(0, 7, f'k{r}_{q}') for q in range(13)] for r in range(4)]
    m.Add(kap[0][0] == c0)
    for r in range(1, 4): m.Add(kap[r][0] == 1)
    trip = [[[m.NewIntVar(0, 7, f't{r}_{b}_{k}') for k in range(3)] for b in range(NB)] for r in range(4)]
    for r in range(4):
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
        # linear expression (3*bool) times something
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
    keys = [sum(a[i][b] * 3 ** (12 - i) for i in range(13)) for b in range(NB)]
    for b in range(NB - 1): m.Add(keys[b] >= keys[b + 1])
    sv = cp_model.CpSolver(); sv.parameters.max_time_in_seconds = T; sv.parameters.num_workers = workers
    st = sv.Solve(m); return sv.StatusName(st)
if __name__ == '__main__':
    T = float(sys.argv[1]); s0 = int(sys.argv[2]) if len(sys.argv) > 2 else None
    print('sub13 K-level (s0=%s):' % s0, model(T, 1, s0), flush=True)
