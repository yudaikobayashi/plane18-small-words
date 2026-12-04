"""ctrl.py -- positive control and closure test for c5mix (p = 2, n = 9).
(1) Build PG(2,9) with h = Frobenius (order 2, Fix = PG(2,3)), z = I+E13 (elation, centre e1, axis x3=0),
    j = I+E12+E23 (one fixed point e1, one fixed line x3=0 in PG(2,9)); form the z-quotient net;
    read row data under EVERY reading choice and test membership in the c5mix solution set.
(2) Closure: every c5mix solution -> explicit net (from_rows) -> net axioms -> every reading is again a solution.
usage: python ctrl.py levelA_p2.txt sol_p2.txt
"""
import sys, itertools
from net import Net, read_rows, all_choices, from_rows, parse_sol_line, parse_levelA, key

p = 2
# GF(9) = F3[i]/(i^2+1), element (a,b) = a + b i
E9 = [(a, b) for a in range(3) for b in range(3)]
def add(x, y): return ((x[0] + y[0]) % 3, (x[1] + y[1]) % 3)
def mulf(x, y): return ((x[0] * y[0] - x[1] * y[1]) % 3, (x[0] * y[1] + x[1] * y[0]) % 3)
ZERO, ONE = (0, 0), (1, 0)
INV = {x: y for x in E9 for y in E9 if mulf(x, y) == ONE}
def frob(x): return (x[0], (-x[1]) % 3)
def norm(v):
    for t in v:
        if t != ZERO:
            iv = INV[t]
            return tuple(mulf(iv, s) for s in v)
pts = sorted({norm(v) for v in itertools.product(E9, repeat=3) if any(t != ZERO for t in v)})
assert len(pts) == 91
pid = {x: n for n, x in enumerate(pts)}
def dot(u, x):
    s = ZERO
    for a, b in zip(u, x): s = add(s, mulf(a, b))
    return s
lines = pts  # line u = {x : u.x = 0}
on = [[dot(u, x) == ZERO for x in pts] for u in lines]
lpts = [frozenset(n for n, x in enumerate(pts) if dot(u, x) == ZERO) for u in lines]
lid = {s: n for n, s in enumerate(lpts)}
def matF3(M):
    def f(x):
        y = []
        for r in range(3):
            s = ZERO
            for c in range(3): s = add(s, mulf(((M[r][c]) % 3, 0), x[c]))
            y.append(s)
        return norm(y)
    return f
zf = matF3([[1, 0, 1], [0, 1, 0], [0, 0, 1]])
jf = matF3([[1, 1, 0], [0, 1, 1], [0, 0, 1]])
hf = lambda x: norm(tuple(frob(t) for t in x))
def perm_pts(f): return [pid[f(x)] for x in pts]
def perm_lines(pp): return [lid[frozenset(pp[q] for q in s)] for s in lpts]
Zp, Jp, Hp = perm_pts(zf), perm_pts(jf), perm_pts(hf)
Zl, Jl, Hl = perm_lines(Zp), perm_lines(Jp), perm_lines(Hp)
Q = pid[norm((ONE, ZERO, ZERO))]
ell = lid[frozenset(n for n, x in enumerate(pts) if x[2] == ZERO)]
# sanity: z elation (fixes exactly the points of ell), j fixes exactly Q, h fixes 13 points; commuting
assert {x for x in range(91) if Zp[x] == x} == set(lpts[ell])
assert [x for x in range(91) if Jp[x] == x] == [Q] and [L for L in range(91) if Jl[L] == L] == [ell]
assert sum(1 for x in range(91) if Hp[x] == x) == 13
for A_, B_ in ((Zp, Jp), (Zp, Hp), (Jp, Hp)):
    assert [A_[B_[x]] for x in range(91)] == [B_[A_[x]] for x in range(91)]
for g in (Jp,):  # every element of <z,j> outside <z> fixes exactly one point
    for a in range(3):
        for b in (1, 2):
            P_ = list(range(91))
            for _ in range(a): P_ = [Zp[q] for q in P_]
            for _ in range(b): P_ = [Jp[q] for q in P_]
            assert sum(1 for x in range(91) if P_[x] == x) == 1
# z-quotient net
offl = [x for x in range(91) if x not in lpts[ell]]
nonQ = [L for L in range(91) if Q not in lpts[L]]
def orbits(perm, items):
    seen = {}; orbs = []
    for x in items:
        if x in seen: continue
        o = sorted({x, perm[x], perm[perm[x]]})
        for y in o: seen[y] = len(orbs)
        orbs.append(o)
    return orbs, seen
Xs, xo = orbits(Zp, offl); Ys, yo = orbits(Zl, nonQ)
assert len(Xs) == 27 and len(Ys) == 27
Qlines = [L for L in range(91) if Q in lpts[L] and L != ell]
lpt = [x for x in lpts[ell] if x != Q]
pcls = [[k for k, L in enumerate(Qlines) if X[0] in lpts[L]][0] for X in Xs]
bcls = [[k for k, x in enumerate(lpt) if x in lpts[Y[0]]][0] for Y in Ys]
inc = set()
for a, X in enumerate(Xs):
    for b, Y in enumerate(Ys):
        if any(x in lpts[L] for x in X for L in Y): inc.add((a, b))
d = dict(P=27, B=27, inc=inc, pcls=pcls, bcls=bcls,
         hp=[xo[Hp[X[0]]] for X in Xs], hb=[yo[Hl[Y[0]]] for Y in Ys],
         jp=[xo[Jp[X[0]]] for X in Xs], jb=[yo[Jl[Y[0]]] for Y in Ys])
N = Net(d, p)
assert N.check_net()

levA = [parse_levelA(l, p) for l in open(sys.argv[1]) if l.strip()]
sols = set()
for l in open(sys.argv[2]):
    if not l.strip(): continue
    n, T = parse_sol_line(l, p)
    s1, s2, phM = levA[n]
    sols.add(key(s1, s2, phM, T))
print('solutions in file:', len(sols))

def norm_key(s1, s2, phM, T):
    T2 = T[:3] + sorted(T[3:], key=lambda t: (t[0], t[1]))
    return key(s1, s2, phM, T2)

nread = 0; found = 0
for ch in all_choices(N):
    r = read_rows(N, *ch); nread += 1
    if norm_key(r[0], r[1], r[2], [(list(a), list(b)) for a, b in r[3]]) in sols: found += 1
print('PG(2,9) readings:', nread, 'in solution set:', found)

# closure test
bad = 0; tested = 0
for k0 in list(sols):
    s1, s2, phM, T = k0
    Nn = from_rows(p, s1, s2, list(phM), [(list(a), list(b)) for a, b in T])
    if not Nn.check_net(): bad += 1; continue
    for ch in all_choices(Nn):
        r = read_rows(Nn, *ch); tested += 1
        if norm_key(r[0], r[1], r[2], [(list(a), list(b)) for a, b in r[3]]) not in sols: bad += 1
print('closure: readings tested', tested, 'outside solution set', bad)
