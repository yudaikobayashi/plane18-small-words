# Arithmetic part for a C3^perp word with (a,b) in a plane of order 18 (generic, restricted to the
# types allowed by the excess bound).  Pencils at + and - points, numbers of lines of each type,
# all pair counts.  Enumerates all vectors of special-line counts.  usage: enum31.py a b [maxsol]
import sys, itertools
from ortools.sat.python import cp_model
from collections import Counter
n = 18
a, b = int(sys.argv[1]), int(sys.argv[2])
Ep, Em = a + 2 * b - 39, b + 2 * a - 39          # excess in half units
assert Ep >= 0 and Em >= 0
types = [(u, v) for u in range(a + 1) for v in range(b + 1)
         if (u - v) % 3 == 0 and 2 <= u + v <= n + 1
         and (u == 0 or u + 2 * v - 3 <= Ep) and (v == 0 or v + 2 * u - 3 <= Em)]
def pencils(sign):
    own, oth, E = (a, b, Ep) if sign > 0 else (b, a, Em)
    T = sorted({(t if sign > 0 else (t[1], t[0])) for t in types})
    T = [t for t in T if t[0] >= 1]           # (own, other)
    res = []
    def rec(i, left, so, sx, cur):
        if left == 0:
            if so == own - 1 and sx == oth: res.append(tuple(cur))
            return
        if i == len(T): return
        o, x = T[i]
        for k in range(left, -1, -1):
            if so + k * (o - 1) > own - 1 or sx + k * x > oth: continue
            rec(i + 1, left - k, so + k * (o - 1), sx + k * x,
                cur + ([((o, x) if sign > 0 else (x, o), k)] if k else []))
    rec(0, n + 1, 0, 0, [])
    return res
P, M = pencils(+1), pencils(-1)
base = {(1, 1), (3, 0), (0, 3)}
def show(p): return {t: k for t, k in p if t not in base}
print('types', types)
print('+ pencils', len(P)); [print('  ', show(p), dict(p).get((1, 1), 0), dict(p).get((3, 0), 0)) for p in P]
print('- pencils', len(M)); [print('  ', show(p), dict(p).get((1, 1), 0), dict(p).get((0, 3), 0)) for p in M]
md = cp_model.CpModel()
mp = [md.NewIntVar(0, a, '') for _ in P]; mm = [md.NewIntVar(0, b, '') for _ in M]
md.Add(sum(mp) == a); md.Add(sum(mm) == b)
nn = {t: md.NewIntVar(0, 400, str(t)) for t in types}
for t in types:
    x, y = t
    sp = sum(dict(p).get(t, 0) * mp[i] for i, p in enumerate(P)); sm = sum(dict(p).get(t, 0) * mm[i] for i, p in enumerate(M))
    if x > 0: md.Add(x * nn[t] == sp)
    else: md.Add(sp == 0)
    if y > 0: md.Add(y * nn[t] == sm)
    else: md.Add(sm == 0)
md.Add(sum(nn[t] * (t[0] * (t[0] - 1) // 2) for t in types) == a * (a - 1) // 2)
md.Add(sum(nn[t] * (t[1] * (t[1] - 1) // 2) for t in types) == b * (b - 1) // 2)
md.Add(sum(nn[t] * t[0] * t[1] for t in types) == a * b)
spec = [t for t in types if t not in base]
class CB(cp_model.CpSolverSolutionCallback):
    def __init__(s): super().__init__(); s.seen = set()
    def on_solution_callback(s):
        s.seen.add(tuple(s.Value(nn[t]) for t in spec))
sv = cp_model.CpSolver(); sv.parameters.enumerate_all_solutions = True; sv.parameters.num_workers = 1
cb = CB(); st = sv.Solve(md, cb)
print(sv.StatusName(st), 'special types', spec)
print('distinct special-line count vectors:', len(cb.seen))
for k in sorted(cb.seen): print('  ', {t: v for t, v in zip(spec, k) if v})
