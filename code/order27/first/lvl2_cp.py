# Independent CP-SAT check of the Level-2 one-P-group model with row 0 fixed to a given rep (from reps2.txt).
# usage: lvl2_cp.py REPID NROWS TL WORKERS
#   NROWS=6: full model (column bijection, cap, autocorrelations/cross-correlations = 3) -> expect INFEASIBLE
#   NROWS<6: relaxed (rows pairwise disjoint instead of bijection; no completeness) -> positive control, prints rows
import sys
from ortools.sat.python import cp_model
rid, NR, TL, W = int(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4])
r0 = [int(c) for c in [l.split() for l in open('reps2.txt')][rid][1]]
m = cp_model.CpModel()
x = {(S, s, u, R): m.NewBoolVar('') for S in range(NR) for s in range(2) for u in range(9) for R in range(6)}
for S in range(NR):
    for s in range(2):
        for u in range(9):
            m.AddExactlyOne(x[S, s, u, R] for R in range(6))
for s in range(2):
    for u in range(9):
        m.Add(x[0, s, u, r0[9 * s + u]] == 1)
        for R in range(6):
            if NR == 6: m.AddExactlyOne(x[S, s, u, R] for S in range(NR))
            else: m.AddAtMostOne(x[S, s, u, R] for S in range(NR))
for S in range(NR):
    for s in range(2):
        for R in range(6):
            for c in range(3):
                m.Add(sum(x[S, s, u, R] for u in range(c, 9, 3)) <= 2)
cache = {}
def AND(a, b):
    z = m.NewBoolVar(''); m.AddBoolOr([a.Not(), b.Not(), z]); m.AddImplication(z, a); m.AddImplication(z, b); return z
for S in range(NR):
    for T in range(S, NR):
        for d in range(1, 9):
            if S == T and d > 4: continue
            m.Add(sum(AND(x[S, s, u, R], x[T, s, (u + d) % 9, R]) for s in range(2) for u in range(9) for R in range(6)) == 3)
# rows 1.. ascending is not imposed (CP-SAT explores all)
sv = cp_model.CpSolver(); sv.parameters.max_time_in_seconds = TL; sv.parameters.num_workers = W
st = sv.Solve(m)
print('rep', rid, 'rows', NR, sv.StatusName(st), '%.1f' % sv.WallTime(), flush=True)
if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
    for S in range(NR):
        print(''.join(str(next(R for R in range(6) if sv.Value(x[S, s, u, R]))) for s in range(2) for u in range(9)))
