# Subplane type, implementation 2 for the fixed-row block (independent of gram13.cpp / canon13.py / fa13c.cpp):
# CP-SAT on the 13 fixed rows only.  Fixed part: incident = 1, non-incident = 3*theta; blocks a in {0,1,2} (12 blocks).
# Conditions: row sums 19, norms 25, pairwise inner products 7 (exact: all cells of fixed rows are modelled);
# column bounds: same-block column pair sum_i a^2 <= 7, distinct-block columns sum_i a a' <= 7, fixed column x
# block column <= 7, column norms <= 25, column sums <= 19.
# Symmetry breaking: line 0 carries a 3 at the first point off line 0 (|S2| >= 3 > 0 by H7 and PGL(3,3) is
# transitive on antiflags); block keys (base-3 over rows) non-increasing.
import sys
from ortools.sat.python import cp_model
from ksub13 import pg23
def run(T, workers=1, antiflag=True):
    inc = pg23(); NB = 12; m = cp_model.CpModel()
    th = [[m.NewBoolVar(f'th{i}_{q}') if not inc[i][q] else None for q in range(13)] for i in range(13)]
    a = [[m.NewIntVar(0, 2, f'a{i}_{b}') for b in range(NB)] for i in range(13)]
    a2 = [[m.NewIntVar(0, 4, f'q{i}_{b}') for b in range(NB)] for i in range(13)]
    for i in range(13):
        for b in range(NB): m.AddMultiplicationEquality(a2[i][b], [a[i][b], a[i][b]])
    if antiflag:
        q0 = next(q for q in range(13) if not inc[0][q]); m.Add(th[0][q0] == 1)
    T3 = lambda i, q: 0 if th[i][q] is None else 3 * th[i][q]
    for i in range(13):
        m.Add(4 + sum(T3(i, q) for q in range(13)) + 3 * sum(a[i]) == 19)
        m.Add(4 + sum(9 * th[i][q] for q in range(13) if th[i][q] is not None) + 3 * sum(a2[i]) == 25)
    prod = {}
    def P(x, y):
        z = m.NewIntVar(0, 4, ''); m.AddMultiplicationEquality(z, [x, y]); return z
    for i in range(13):
        for k in range(i + 1, 13):
            fixed = 0; terms = []
            for q in range(13):
                xi = 1 if inc[i][q] else None; xk = 1 if inc[k][q] else None
                if xi and xk: fixed += 1
                elif xi and not xk: terms.append(3 * th[k][q])
                elif xk and not xi: terms.append(3 * th[i][q])
                else:
                    b = m.NewBoolVar(''); m.AddBoolAnd([th[i][q], th[k][q]]).OnlyEnforceIf(b)
                    m.AddBoolOr([th[i][q].Not(), th[k][q].Not()]).OnlyEnforceIf(b.Not()); terms.append(9 * b)
            m.Add(fixed + sum(terms) + 3 * sum(P(a[i][b], a[k][b]) for b in range(NB)) == 7)
    for b in range(NB):
        m.Add(sum(a2[i][b] for i in range(13)) <= 7)
        m.Add(sum(a[i][b] for i in range(13)) <= 19)
        for b2 in range(b + 1, NB): m.Add(sum(P(a[i][b], a[i][b2]) for i in range(13)) <= 7)
        for q in range(13):
            terms = []
            for i in range(13):
                if inc[i][q]: terms.append(a[i][b])
                else:
                    z = m.NewIntVar(0, 6, ''); m.Add(z == 3 * a[i][b]).OnlyEnforceIf(th[i][q]); m.Add(z == 0).OnlyEnforceIf(th[i][q].Not())
                    terms.append(z)
            m.Add(sum(terms) <= 7)
    keys = [sum(a[i][b] * 3 ** (12 - i) for i in range(13)) for b in range(NB)]
    for b in range(NB - 1): m.Add(keys[b] >= keys[b + 1])
    sv = cp_model.CpSolver(); sv.parameters.max_time_in_seconds = T; sv.parameters.num_workers = workers
    return sv.StatusName(sv.Solve(m))
if __name__ == '__main__':
    print('sub13 fixed rows (CP-SAT):', run(float(sys.argv[1]), int(sys.argv[2]) if len(sys.argv) > 2 else 1), flush=True)
