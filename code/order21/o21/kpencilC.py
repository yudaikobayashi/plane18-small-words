# Implementation C of the f=7 K-level pencil test (written separately from kpencil.py [CP-SAT] and kpencilB.py
# [unary order encoding]): ONE-HOT encoding.  Each unknown entry x has booleans [x = v], v = 0..ub, exactly one.
# Then  sum x = sum_v v*[x=v],  x*y = sum_{a,b>=1} a*b*([x=a] AND [y=b]),  x*x = sum_a a^2 [x=a],
# every condition is a cardinality constraint over a multiset of literals (multiplicities by copy variables),
# encoded with totalizers; solved by pysat's Cadical195 (CaDiCaL 1.9.5).  Conditions identical to kpencil.py:
# 16 rows (7 fixed rows of the class + 9 rows of the 3 pencil cycles, c = 2,1,1 on column j0), rows exact,
# column j0 exact against every column, other column sums/norms/products <= 19/25/7.
# Bounds: kappa <= 2, cycle entries <= 4 (c^2 + e^2 <= 25).
import sys, os, time
from collections import Counter
from pysat.formula import IDPool
from pysat.card import CardEnc, EncType
from pysat.solvers import Solver
from classes7 import load, NB, F
def solve(Xr):
    pool = IDPool(); cls = []
    def onehot(name, ub):
        v = [pool.id((name, k)) for k in range(ub + 1)]
        cls.extend(CardEnc.equals(v, 1, vpool=pool, encoding=EncType.pairwise).clauses)
        return ('oh', v)
    ands = {}
    def AND(a, b):
        k = (min(a, b), max(a, b))
        if k not in ands:
            z = pool.id(('and',) + k); ands[k] = z; cls.extend([[-z, a], [-z, b], [z, -a, -b]])
        return ands[k]
    def val_terms(x):                 # x -> (const, [(lit, mult)])
        if isinstance(x, int): return x, []
        v = x[1]; return 0, [(v[k], k) for k in range(1, len(v))]
    def prod_terms(x, y):
        if isinstance(x, int) and isinstance(y, int): return x * y, []
        if isinstance(x, int): c, t = val_terms(y); return 0, [(l, m * x) for l, m in t]
        if isinstance(y, int): c, t = val_terms(x); return 0, [(l, m * y) for l, m in t]
        if x is y: return 0, [(x[1][k], k * k) for k in range(1, len(x[1]))]
        return 0, [(AND(x[1][a], y[1][b]), a * b) for a in range(1, len(x[1])) for b in range(1, len(y[1]))]
    seen = set()
    def constrain(const, terms, rhs, how):
        k = rhs - const
        if k < 0: cls.append([]); return
        cnt = Counter()
        for l, m in terms:
            if m: cnt[l] += m
        key = (how, k, tuple(sorted(cnt.items())))
        if key in seen: return
        seen.add(key)
        lits = []
        for l, m in cnt.items():
            if m > k:                  # a single literal with weight > k must be false
                cls.append([-l]); continue
            lits.append(l)
            for t in range(m - 1):
                z = pool.id(('dup', l, t)); cls.extend([[-z, l], [z, -l]]); lits.append(z)
        if how == 'eq':
            if k > len(lits): cls.append([]); return
            if not lits: return
            cls.extend(CardEnc.equals(lits, k, vpool=pool, encoding=EncType.totalizer).clauses)
        elif lits and k < len(lits):
            cls.extend(CardEnc.atmost(lits, k, vpool=pool, encoding=EncType.totalizer).clauses)
    C = [2, 1, 1]
    kap = [[C[r]] + [onehot(('k', r, j), 2) for j in range(1, F)] for r in range(3)]
    tri = [[[onehot(('t', r, b, k), 4) for k in range(3)] for b in range(NB)] for r in range(3)]
    rows = [list(Xr[i]) for i in range(7)]
    for r in range(3):
        for rot in range(3):
            row = list(kap[r])
            for b in range(NB): row += [tri[r][b][(k - rot) % 3] for k in range(3)]
            rows.append(row)
    n = len(rows); M = len(rows[0])
    def lin(xs):
        c = 0; t = []
        for x in xs:
            a, b = val_terms(x); c += a; t += b
        return c, t
    def dot(xs, ys):
        c = 0; t = []
        for x, y in zip(xs, ys):
            a, b = prod_terms(x, y); c += a; t += b
        return c, t
    for i in range(7, n):
        c, t = lin(rows[i]); constrain(c, t, 19, 'eq')
    for i in range(n):
        for k in range(max(i, 7), n):
            c, t = dot(rows[i], rows[k]); constrain(c, t, 25 if i == k else 7, 'eq')
    cols = [[rows[i][j] for i in range(n)] for j in range(M)]
    for j in range(M):
        c, t = lin(cols[j]); constrain(c, t, 19, 'le')
        for j2 in range(j, M):
            c, t = dot(cols[j], cols[j2])
            constrain(c, t, 25 if j == j2 else 7, 'eq' if j == 0 else 'le')
    with Solver(name='cadical195', bootstrap_with=cls) as s:
        r = s.solve()
    return ('SAT' if r else 'UNSAT'), pool.top, len(cls)
if __name__ == '__main__':
    C = load(); todo = [int(x) for x in sys.argv[1:]]; donef = 'kC_done.txt'
    for c in todo:
        done = {int(l.split()[0]) for l in open(donef)} if os.path.exists(donef) else set()
        if c in done: continue
        t0 = time.time(); st, nv, nc = solve(C[c])
        line = f'{c} {st} {time.time() - t0:.1f} vars={nv} clauses={nc}'
        open(donef, 'a').write(line + '\n'); print(line, flush=True)
