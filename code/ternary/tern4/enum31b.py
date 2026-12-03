# Faster arithmetic enumeration: loop over the special-line counts, then check by one CP-SAT
# solve that the + and - pencils can be distributed (same constraints as enum31.py).
# usage: enum31b.py a b
import sys, itertools
from ortools.sat.python import cp_model
src = open(r'C:\Users\yudai\Documents\plane11-work\code18\agents\tern4\enum31.py').read().split('md = cp_model')[0]
import io, contextlib
g = {}
with contextlib.redirect_stdout(io.StringIO()): exec(src, g)
a, b, types, P, M, base = g['a'], g['b'], g['types'], g['P'], g['M'], g['base']
spec = [t for t in types if t not in base]
print('special', spec, flush=True)
def feasible(cnt):
    md = cp_model.CpModel()
    mp = [md.NewIntVar(0, a, '') for _ in P]; mm = [md.NewIntVar(0, b, '') for _ in M]
    md.Add(sum(mp) == a); md.Add(sum(mm) == b)
    nn = {t: md.NewIntVar(0, 400, '') for t in types}
    for t in spec: md.Add(nn[t] == cnt[t])
    for t in types:
        x, y = t
        sp = sum(dict(p).get(t, 0) * mp[i] for i, p in enumerate(P)); sm = sum(dict(p).get(t, 0) * mm[i] for i, p in enumerate(M))
        md.Add(x * nn[t] == sp) if x > 0 else md.Add(sp == 0)
        md.Add(y * nn[t] == sm) if y > 0 else md.Add(sm == 0)
    md.Add(sum(nn[t] * (t[0] * (t[0] - 1) // 2) for t in types) == a * (a - 1) // 2)
    md.Add(sum(nn[t] * (t[1] * (t[1] - 1) // 2) for t in types) == b * (b - 1) // 2)
    md.Add(sum(nn[t] * t[0] * t[1] for t in types) == a * b)
    sv = cp_model.CpSolver(); sv.parameters.num_workers = 1
    st = sv.Solve(md)
    if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        dp = {k: sv.Value(v) for k, v in zip(range(len(P)), mp) if sv.Value(v)}
        return True
    return False
# per-point linear identities give quick filters: sum over + points of (#special incidences weighted by excess)
Ep, Em = a + 2 * b - 39, b + 2 * a - 39
ranges = []
for (u, v) in spec:
    ub = 400
    if u: ub = min(ub, a * (Ep // max(1, u + 2 * v - 3)) // u if u + 2 * v - 3 > 0 else ub)
    if v: ub = min(ub, b * (Em // max(1, v + 2 * u - 3)) // v if v + 2 * u - 3 > 0 else ub)
    ub = min(ub, (a * (a - 1) // 2) // max(1, u * (u - 1) // 2) if u > 1 else ub, (b * (b - 1) // 2) // max(1, v * (v - 1) // 2) if v > 1 else ub)
    ranges.append(range(ub + 1))
sols = []
for vec in itertools.product(*ranges):
    cnt = dict(zip(spec, vec))
    if sum(u * (u + 2 * v - 3) * c for (u, v), c in cnt.items()) != a * Ep: continue
    if sum(v * (v + 2 * u - 3) * c for (u, v), c in cnt.items()) != b * Em: continue
    r30 = a * (a - 1) // 2 - sum(c * u * (u - 1) // 2 for (u, v), c in cnt.items())
    r03 = b * (b - 1) // 2 - sum(c * v * (v - 1) // 2 for (u, v), c in cnt.items())
    r11 = a * b - sum(c * u * v for (u, v), c in cnt.items())
    if r30 < 0 or r03 < 0 or r11 < 0 or r30 % 3 or r03 % 3: continue
    if feasible(cnt):
        sols.append(cnt); print('  ', {t: c for t, c in cnt.items() if c}, flush=True)
print('total', len(sols))
