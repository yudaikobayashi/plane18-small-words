"""Stronger trace model (see trace_ls.py): signed linear space on S, every point on n+1 blocks,
block types (u,v) with u = v mod 3, plus the per-point excess identity
  sum over blocks through a + point of (u+2v-3)/3 = K+ = 2(s-n-2)/3 - (a-1)/3,
  sum over blocks through a - point of (v+2u-3)/3 = K-  (same with b).
usage: trace31c.py n a b timelimit out.json [cases.json index]   (1 worker)"""
import sys, itertools, time
from ortools.sat.python import cp_model
n, a, b = map(int, sys.argv[1:4]); tl = float(sys.argv[4]) if len(sys.argv) > 4 else 600
s = a + b; sg = [1] * a + [-1] * b; P = range(s)
# excess: s-1 = sum cost; cost - (1 + j/2) = (u+2v-3)/2 at + point
twoeps_p = 2 * (s - 1 - (n + 1)) - (a - 1); twoeps_m = 2 * (s - 1 - (n + 1)) - (b - 1)
assert twoeps_p % 3 == 0 and twoeps_m % 3 == 0, 'a = b mod 3 needed'
Kp, Km = twoeps_p // 3, twoeps_m // 3
print('K+,K- =', Kp, Km, flush=True)
if Kp < 0 or Km < 0: print('INFEASIBLE (bound)'); sys.exit()
allowed = [(u, v) for u in range(a + 1) for v in range(b + 1) if (u - v) % 3 == 0 and 2 <= u + v <= n + 1
           and (u == 0 or (u + 2 * v - 3) // 3 <= Kp) and (v == 0 or (v + 2 * u - 3) // 3 <= Km)]
m = cp_model.CpModel()
c = {t: m.NewBoolVar('') for t in itertools.combinations(P, 3)}
def C(*x): return c[tuple(sorted(x))]
for p, q in itertools.combinations(P, 2):
    others = [r for r in P if r not in (p, q)]
    for r, t in itertools.combinations(others, 2):
        m.AddBoolOr([C(p, q, r).Not(), C(p, q, t).Not(), C(p, r, t)])
        m.AddBoolOr([C(p, q, r).Not(), C(p, q, t).Not(), C(q, r, t)])
U, V = {}, {}
for p, q in itertools.combinations(P, 2):
    u = m.NewIntVar(0, a, ''); v = m.NewIntVar(0, b, '')
    m.Add(u == sum(1 for x in (p, q) if sg[x] > 0) + sum(C(p, q, r) for r in P if r not in (p, q) and sg[r] > 0))
    m.Add(v == sum(1 for x in (p, q) if sg[x] < 0) + sum(C(p, q, r) for r in P if r not in (p, q) and sg[r] < 0))
    m.AddAllowedAssignments([u, v], allowed)
    U[p, q] = U[q, p] = u; V[p, q] = V[q, p] = v
for p in P:
    others = [q for q in P if q != p]
    reps, zs = [], []
    for i, q in enumerate(others):
        prev = [C(p, q0, q) for q0 in others[:i]]
        r = m.NewBoolVar('')
        for x in prev: m.AddImplication(r, x.Not())
        m.AddBoolOr(prev + [r])
        reps.append(r)
        kv = m.NewIntVar(0, max(Kp, Km), '')
        if sg[p] > 0:
            tab = [(u, v, (u + 2 * v - 3) // 3) for (u, v) in allowed if u >= 1]
        else:
            tab = [(u, v, (v + 2 * u - 3) // 3) for (u, v) in allowed if v >= 1]
        m.AddAllowedAssignments([U[p, q], V[p, q], kv], tab)
        z = m.NewIntVar(0, max(Kp, Km), '')
        m.Add(z == kv).OnlyEnforceIf(r); m.Add(z == 0).OnlyEnforceIf(r.Not())
        zs.append(z)
    m.Add(sum(reps) == n + 1)
    m.Add(sum(zs) == (Kp if sg[p] > 0 else Km))
# fixed special-line counts (case list from cases_17_14.json style): argv[6] = json file, argv[7] = case index
if len(sys.argv) > 7:
    import json as _j
    case = {(u, v): c for u, v, c in _j.load(open(sys.argv[6]))[int(sys.argv[7])]}
    print('case', int(sys.argv[7]), case, flush=True)
    base = {(1, 1), (3, 0), (0, 3)}
    for t in allowed:
        if t in base: continue
        k = t[0] + t[1]; zs = []
        for p, q in itertools.combinations(P, 2):
            z = m.NewBoolVar('')
            bu = m.NewBoolVar(''); bv = m.NewBoolVar('')
            m.Add(U[p, q] == t[0]).OnlyEnforceIf(bu); m.Add(U[p, q] != t[0]).OnlyEnforceIf(bu.Not())
            m.Add(V[p, q] == t[1]).OnlyEnforceIf(bv); m.Add(V[p, q] != t[1]).OnlyEnforceIf(bv.Not())
            m.AddBoolAnd([bu, bv]).OnlyEnforceIf(z); m.AddBoolOr([bu.Not(), bv.Not()]).OnlyEnforceIf(z.Not())
            zs.append(z)
        m.Add(sum(zs) == case.get(t, 0) * k * (k - 1) // 2)
sol = cp_model.CpSolver(); sol.parameters.num_workers = 1; sol.parameters.max_time_in_seconds = tl
t0 = time.time(); st = sol.Solve(m)
print(f'n={n} (a,b)=({a},{b}) s={s}: {sol.StatusName(st)} {time.time()-t0:.0f}s', flush=True)
if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
    blocks = {frozenset([p, q] + [r for r in P if r not in (p, q) and sol.Value(C(p, q, r))])
              for p, q in itertools.combinations(P, 2)}
    from collections import Counter
    ty = Counter((sum(1 for x in B if sg[x] > 0), sum(1 for x in B if sg[x] < 0)) for B in blocks)
    print("  block types:", dict(sorted(ty.items())), flush=True)
    import json; json.dump({"a": a, "b": b, "blocks": sorted(sorted(B) for B in blocks)}, open(sys.argv[5] if len(sys.argv) > 5 else f"trace_{a}_{b}.json", "w"))
