"""Lower bound for rank_3 of the 17x17 quotient matrix K of an order-19 collineation (antiflag type),
K K^T = K^T K = 18(I+J), row/column sums 18, rows/columns of the six types (4,3,1^11) (4,2^3,1^8) (3^3,1^9)
(3^2,2^3,1^6) (3,2^6,1^3) (2^9).   (agents/ternary_W2.md)

Mod 3 abstraction of a rank <= r matrix:  Kbar_ij = phi_j(x_i), x_i in F3^r (row vectors), phi_j in (F3^r)^*.
Counts n_v (rows equal to vector v), m_f (columns equal to functional f), each summing to 17.
Constraints (all necessary):
  row v used  -> #{cols: f(v) != 0} in {9,12}, #{cols: f(v) = -1} in {0,3} (wt 12) / {0,3,6,9} (wt 9)
  col f used  -> same with rows
  sum_i x_i = 0, sum_j phi_j = 0              (row/column sums 18 == 0)
  sum_i x_i x_i^T = 0, sum_j phi_j phi_j^T = 0 (KK^T == 0 and K^T K == 0 mod 3, with full-rank factors;
                                                for lower-rank solutions these are still implied? see note)
Note: if rank Kbar = r' < r one can still write Kbar = X Phi with X, Phi of rank r' inside F3^r, and the
Gram conditions are then only needed on the image; we impose them only in the form  X^T X Phi = 0 ... to stay
safe we impose the weaker, always-valid conditions  (Kbar Kbar^T = 0, Kbar^T Kbar = 0)  directly:
  for used rows v, w:  sum_f m_f f(v) f(w) == 0 (mod 3);   for used cols f, g: sum_v n_v f(v) g(v) == 0 (mod 3).
INFEASIBLE for r  =>  rank_3 K > r.
usage: tw2_rank19.py r [timeout]
"""
import sys, itertools
from ortools.sat.python import cp_model

r = int(sys.argv[1]); T = float(sys.argv[2]) if len(sys.argv) > 2 else 600
vecs = [v for v in itertools.product(range(3), repeat=r) if any(v)]
dot = lambda f, v: sum(a * b for a, b in zip(f, v)) % 3
M = cp_model.CpModel()
n = {v: M.NewIntVar(0, 17, f"n{v}") for v in vecs}
m = {f: M.NewIntVar(0, 17, f"m{f}") for f in vecs}
un = {v: M.NewBoolVar('') for v in vecs}
um = {f: M.NewBoolVar('') for f in vecs}
for v in vecs:
    M.Add(n[v] >= 1).OnlyEnforceIf(un[v]); M.Add(n[v] == 0).OnlyEnforceIf(un[v].Not())
    M.Add(m[v] >= 1).OnlyEnforceIf(um[v]); M.Add(m[v] == 0).OnlyEnforceIf(um[v].Not())
M.Add(sum(n.values()) == 17); M.Add(sum(m.values()) == 17)

def weight_cons(used, cnt_other, x, is_row):
    nz = [cnt_other[f] for f in vecs if (dot(f, x) if is_row else dot(x, f)) != 0]
    mi = [cnt_other[f] for f in vecs if (dot(f, x) if is_row else dot(x, f)) == 2]
    w = M.NewIntVar(0, 17, ''); M.Add(w == sum(nz)).OnlyEnforceIf(used)
    k = M.NewIntVar(0, 17, ''); M.Add(k == sum(mi)).OnlyEnforceIf(used)
    b12 = M.NewBoolVar('')
    M.Add(w == 12).OnlyEnforceIf([used, b12]); M.Add(w == 9).OnlyEnforceIf([used, b12.Not()])
    M.AddAllowedAssignments([b12, k], [(1, 0), (1, 3), (0, 0), (0, 3), (0, 6), (0, 9)]).OnlyEnforceIf(used)

for v in vecs:
    weight_cons(un[v], m, v, True)
    weight_cons(um[v], n, v, False)
# sums == 0 mod 3
for c in range(r):
    q1 = M.NewIntVar(-40, 40, ''); M.Add(sum(n[v] * v[c] for v in vecs) == 3 * q1)
    q2 = M.NewIntVar(-40, 40, ''); M.Add(sum(m[f] * f[c] for f in vecs) == 3 * q2)
# Gram conditions on used pairs
for i, v in enumerate(vecs):
    for w in vecs[i:]:
        both = M.NewBoolVar(''); M.AddBoolAnd([un[v], un[w]]).OnlyEnforceIf(both)
        M.AddBoolOr([un[v].Not(), un[w].Not()]).OnlyEnforceIf(both.Not())
        q = M.NewIntVar(-200, 200, '')
        M.Add(sum(m[f] * ((dot(f, v) * dot(f, w)) % 3) for f in vecs) == 3 * q).OnlyEnforceIf(both)
        both2 = M.NewBoolVar(''); M.AddBoolAnd([um[v], um[w]]).OnlyEnforceIf(both2)
        M.AddBoolOr([um[v].Not(), um[w].Not()]).OnlyEnforceIf(both2.Not())
        q2 = M.NewIntVar(-200, 200, '')
        M.Add(sum(n[x] * ((dot(v, x) * dot(w, x)) % 3) for x in vecs) == 3 * q2).OnlyEnforceIf(both2)
S = cp_model.CpSolver(); S.parameters.max_time_in_seconds = T; S.parameters.num_workers = 4
st = S.Solve(M)
print(f"r={r}: {S.StatusName(st)} {S.WallTime():.1f}s", flush=True)
if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
    print('rows', {v: S.Value(n[v]) for v in vecs if S.Value(n[v])})
    print('cols', {f: S.Value(m[f]) for f in vecs if S.Value(m[f])})
