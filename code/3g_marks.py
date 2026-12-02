# Abelian E = Z3^3 <= Stab(X) containing a subplane-type element g (Fix g = pi0 = PG(2,3)).
import ctypes; ctypes.windll.kernel32.SetPriorityClass(ctypes.windll.kernel32.GetCurrentProcess(), 0x40)  # Idle priority
# E/<g> = Ebar ~ Z3^2 <= PGL(3,3) acts faithfully on pi0 (3 conjugacy classes, 3g_pgl33.py).
# For every Ebar-class and every Ebar-invariant X0 = X cap pi0, CP-SAT looks for an assignment of
# types (F1,F7,F13,E19,Pi) to the 12 other cyclic subgroups + fixed counts s on X, such that the
# Burnside marks equations for E on points, on lines and on X have nonnegative integer solutions.
# usage: 3g_marks.py T27|S28|S24
import sys, pickle, itertools
from ortools.sat.python import cp_model
D = pickle.load(open('3g_pgl33.pkl', 'rb'))
pts, lines, classes = D['pts'], [set(L) for L in D['lines']], D['classes']
ID = tuple(range(13))
def comp(p, q): return tuple(p[q[i]] for i in range(13))
def fixp(p): return frozenset(i for i in range(13) if p[i] == i)
def fixl(p): return frozenset(j for j, L in enumerate(lines) if {p[i] for i in L} == L)
X = sys.argv[1]
size = {'T27': 27, 'S28': 28, 'S24': 24, 'NONE': 0}[X]
# E = F3^3, g = (1,0,0); cyclic subgroups = nonzero vectors up to sign; subgroups of order 9 = 2-dim subspaces
vecs = [v for v in itertools.product(range(3), repeat=3) if v != (0, 0, 0)]
def canon(v):
    f = next(x for x in v if x); return tuple((x * pow(f, -1, 3)) % 3 for x in v)
cyc = sorted({canon(v) for v in vecs})
assert len(cyc) == 13
planes = sorted({frozenset(canon(v) for v in vecs if (v[0]*a + v[1]*b + v[2]*c) % 3 == 0) for (a, b, c) in cyc}, key=sorted)
assert len(planes) == 13 and all(len(P) == 4 for P in planes)
g = (1, 0, 0)

def run(Eb):
    els = [p for p in Eb if p != ID]
    # pick generators H1,H2 of Ebar
    H1 = els[0]
    H1s = {ID, H1, comp(H1, H1)}
    H2 = next(p for p in els if p not in H1s)
    def ebar(b, c):
        p = ID
        for _ in range(b): p = comp(p, H1)
        for _ in range(c): p = comp(p, H2)
        return p
    assert len({ebar(b, c) for b in range(3) for c in range(3)}) == 9
    FixE = frozenset.intersection(*[fixp(p) for p in els]); FixEL = frozenset.intersection(*[fixl(p) for p in els])
    # invariant subsets X0
    orbs = []; seen = set()
    for i in range(13):
        if i in seen: continue
        o = {p[i] for p in Eb}; seen |= o; orbs.append(o)
    results = []
    for k in range(len(orbs) + 1):
        for ch in itertools.combinations(orbs, k):
            X0 = set().union(*ch) if ch else set()
            if X == 'NONE' and X0: continue
            if X == 'T27' and len(X0) not in (0, 3, 6, 9): continue
            if X == 'S28' and len(X0) not in (1, 4, 7, 10): continue
            if X == 'S24' and len(X0) not in (0, 3, 6): continue
            res = model(Eb, ebar, X0, FixE, FixEL)
            results.append((sorted(X0), res))
    return results

def model(Eb, ebar, X0, FixE, FixEL):
    m = cp_model.CpModel()
    info = {}
    for v in cyc:
        if v == g: continue
        p = ebar(v[1], v[2]); F = fixp(p); FL = fixl(p)
        kind = 'tv' if len(F) == 4 else 'ru'
        # centre / axis of the induced collineation on pi0
        if kind == 'ru':
            Qb = next(iter(F))
        else:
            Qb = next(iter(set.intersection(*[lines[j] for j in FL])))  # centre = common point of fixed lines
        types = {'Pi': 13}
        if kind == 'ru': types.update({'F1': 1, 'F7': 7, 'F13': 13})
        else: types.update({'F7': 7, 'F13': 13, 'E19': 19})
        tv = {t: m.NewBoolVar(f'{v}{t}') for t in types}
        m.AddExactlyOne(tv.values())
        f = m.NewIntVar(1, 19, f'f{v}'); m.Add(f == sum(types[t] * tv[t] for t in tv))
        s = m.NewIntVar(0, 13, f's{v}')
        x0 = len(X0 & F); qin = Qb in X0
        j = m.NewIntVar(0, 4, f'j{v}'); m.Add(s == x0 + 3 * j)
        if X == 'T27':
            m.AddAllowedAssignments([s], [(0,), (3,), (6,), (9,)])
            if 'F1' in tv:
                if qin: m.Add(tv['F1'] == 0)
                m.Add(s == 0).OnlyEnforceIf(tv['F1'])
            for t in ('F7', 'F13', 'E19'):
                if t in tv:
                    if not qin: m.Add(tv[t] == 0)
                    m.Add(s >= 3).OnlyEnforceIf(tv[t])
            if 'E19' in tv:
                b = m.NewBoolVar(''); m.Add(s == 3).OnlyEnforceIf([tv['E19'], b]); m.Add(s == 9).OnlyEnforceIf([tv['E19'], b.Not()])
        elif X == 'S28':
            m.AddAllowedAssignments([s], [(1,), (4,), (7,), (10,)])
            if 'F1' in tv:
                if not qin: m.Add(tv['F1'] == 0)
                m.Add(s == 1).OnlyEnforceIf(tv['F1'])
            for t in ('F7', 'F13', 'E19'):
                if t in tv:
                    if qin: m.Add(tv[t] == 0)
            if 'E19' in tv:
                b = m.NewBoolVar(''); m.Add(s == 4).OnlyEnforceIf([tv['E19'], b]); m.Add(s == 10).OnlyEnforceIf([tv['E19'], b.Not()])
        elif X == 'S24':
            m.AddAllowedAssignments([s], [(0,), (3,), (6,)])
            if 'F1' in tv:
                if qin: m.Add(tv['F1'] == 0)
                m.Add(s == 0).OnlyEnforceIf(tv['F1'])
            for t in ('F7', 'F13', 'E19'):
                if t in tv and qin: m.Add(tv[t] == 0)
            if 'E19' in tv: m.Add(s != 3).OnlyEnforceIf(tv['E19'])
        info[v] = dict(F=F, FL=FL, kind=kind, tv=tv, f=f, s=s)
    # flag lifts of the same hbar have disjoint extra fixed points on the common axis line (15 points off pi0)
    for (b, c) in [(1, 0), (0, 1), (1, 1), (1, 2)]:
        lifts = [canon((a, b, c)) for a in range(3)]
        extra = []
        for v in lifts:
            I = info[v]; e = m.NewIntVar(0, 18, '')
            isflag = sum(I['tv'][t] for t in I['tv'] if t != 'Pi')
            m.Add(e == I['f'] - len(I['F'])).OnlyEnforceIf(isflag == 1) if False else None
            fl = m.NewBoolVar(''); m.Add(sum(I['tv'][t] for t in I['tv'] if t != 'Pi') == 1).OnlyEnforceIf(fl)
            m.Add(I['tv']['Pi'] == 1).OnlyEnforceIf(fl.Not())
            m.Add(e == I['f'] - len(I['F'])).OnlyEnforceIf(fl); m.Add(e == 0).OnlyEnforceIf(fl.Not())
            extra.append(e)
        m.Add(sum(extra) <= 15)
    # marks: subgroups of E
    subs = [frozenset()] + [frozenset([v]) for v in cyc] + planes + ['E']
    def order(H): return 1 if H == frozenset() else (3 if H != 'E' and len(H) == 1 else (27 if H == 'E' else 9))
    def contains(H, K):  # K <= H
        if H == 'E': return True
        if K == 'E': return False
        if K == frozenset(): return True
        if len(K) == 1:
            (v,) = K
            return v in H
        return H == K
    import os
    LAY = os.environ.get('LAYERS', 'pts,lns,X').split(',')
    for omega, tot in [w for w in (('pts', 343), ('lns', 343), ('X', size)) if w[0] in LAY]:
        a = {i: m.NewIntVar(0, 343, f'a{omega}{i}') for i in range(len(subs))}
        def fixcount(K):
            return sum(a[i] * (27 // order(H)) for i, H in enumerate(subs) if contains(H, K))
        m.Add(fixcount(frozenset()) == tot)
        for v in cyc:
            K = frozenset([v])
            if v == g:
                val = 13 if omega != 'X' else len(X0)
                m.Add(fixcount(K) == val)
            else:
                m.Add(fixcount(K) == (info[v]['f'] if omega != 'X' else info[v]['s']))
        for P in planes:
            if g in P:
                (b, c) = next((v[1], v[2]) for v in P if v != g)
                p = ebar(b, c)
                val = len(fixp(p)) if omega == 'pts' else (len(fixl(p)) if omega == 'lns' else len(X0 & fixp(p)))
                m.Add(fixcount(P) == val)
        m.Add(fixcount('E') == (len(FixE) if omega == 'pts' else (len(FixEL) if omega == 'lns' else len(X0 & FixE))))
        if omega == 'X' and X in ('S28', 'S24'):
            m.Add(a[0] == 0)  # no regular orbit on X
    solver = cp_model.CpSolver(); solver.parameters.max_time_in_seconds = 60; solver.parameters.num_workers = 3
    st = solver.Solve(m)
    if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        sol = {str(v): (next(t for t in info[v]['tv'] if solver.Value(info[v]['tv'][t])), solver.Value(info[v]['s'])) for v in info}
        return ('FEASIBLE', sol)
    return (solver.StatusName(st),)

for ci, Eb in enumerate(classes):
    res = run(Eb)
    for X0, r in res:
        print(X, 'class', ci, 'X0', X0, r[0], r[1] if len(r) > 1 else '', flush=True)
