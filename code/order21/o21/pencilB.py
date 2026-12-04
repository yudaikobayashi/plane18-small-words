# Implementation B of the f=7 "pencil" subproblem (written independently of lift7.py / pencilX.py).
# Incidence model: y(i,j,g) = [point (j,g) lies on line (i,0)], i in R.  Line (i,h) = tau^h (i,0) contains (j,g)
# iff y(i,j,g-h).  t: line (i,h) -> (rp i, 2h), point (j,g) -> (cp j, 2g)  =>  y(i,j,g) = y(rp i, cp j, 2g)
# (variables merged by union-find over these orbits).
# R = 7 fixed line orbits (rows 0..6, K known from the class) + 3 line-orbit 3-cycles through the tau-orbit of P
# (rows 7..15; K on column j0 = 2,1,1 per cycle, all other cells free).
# Constraints:  (a) every line of R has 19 points;  (b) two distinct lines of R meet in exactly one point;
# (c) two distinct points lie on at most one line of R, exactly one if one of them is in the orbit j0 = column 0;
# (d) known cells: |{g : y(i,j,g)}| = K_ij.
# Normalisation (weaker than in A): for each column 3-cycle, the first fixed row with K>0 on its first column contains
# the point g=0 there; for each line 3-cycle in R, its representative contains (j0, 0).  No multiplier normalisation.
# Solver: pysat Cadical195 (CaDiCaL 1.9.5 inside python-sat; a different build from the CaDiCaL 3.0.1 binary of A).
import sys, os, time, json
from pysat.formula import CNF, IDPool
from pysat.card import CardEnc, EncType
from pysat.solvers import Solver

P = 7; MUL = 2; F = 7; NB = 14; M = F + 3 * NB
def colperm(j): return j if j < F else F + 3 * ((j - F) // 3) + ((j - F) % 3 + 1) % 3
R = list(range(7)) + list(range(F, F + 9))       # rows 7..15 = cycles 0,1,2
def rowperm(i): return colperm(i)
J0COL = {F + 0: 2, F + 1: 2, F + 2: 2, F + 3: 1, F + 4: 1, F + 5: 1, F + 6: 1, F + 7: 1, F + 8: 1}

class UF:
    def __init__(s): s.p = {}
    def f(s, x):
        s.p.setdefault(x, x)
        while s.p[x] != x: s.p[x] = s.p[s.p[x]]; x = s.p[x]
        return x
    def u(s, a, b): a, b = s.f(a), s.f(b); s.p[max(a, b)] = min(a, b)

def make(Krows):
    Kc = {}
    for i in range(7):
        for j in range(M): Kc[(i, j)] = Krows[i][j]
    for i, v in J0COL.items(): Kc[(i, 0)] = v
    norm = []
    for bb in range(NB):
        j = F + 3 * bb; r = next((r for r in range(7) if Krows[r][j] > 0), None)
        if r is not None: norm.append((r, j))
    for cyc in range(3): norm.append((F + 3 * cyc, 0))
    return make_generic(M, [colperm(j) for j in range(M)], R, Kc, 0, 19, norm)

def make_generic(M, pi, R, Kc, j0, rowsum, norm, mul=MUL):
    """M orbits, pi = t on orbit indices (same for rows/cols), R rows, Kc known cells {(i,j): K},
    j0 = the complete column, rowsum = n+1, norm = list of (i,j): y(i,j,0) = 1."""
    uf = UF()
    for i in R:
        for j in range(M):
            for g in range(P): uf.u((i, j, g), (pi[i], pi[j], mul * g % P))
    pool = IDPool(start_from=1); cls = []
    y = lambda i, j, g: pool.id(('y',) + uf.f((i, j, g % P)))
    def known(i, j): return (i, j) in Kc
    def nonzero(i, j): return not known(i, j) or Kc[(i, j)] > 0
    andc = {}
    def AND(a, b):
        if a == b: return a
        key = (min(a, b), max(a, b))
        if key not in andc:
            z = pool.id(('a',) + key); andc[key] = z; cls.extend([[-z, a], [-z, b], [z, -a, -b]])
        return andc[key]
    def exactly(lits, k):
        if not lits:
            if k: cls.append([])
            return
        cls.extend(CardEnc.equals(lits, k, vpool=pool, encoding=EncType.totalizer if k > 1 else EncType.ladder).clauses)
    def atmost1(lits):
        if len(lits) > 1: cls.extend(CardEnc.atmost(lits, 1, vpool=pool, encoding=EncType.ladder).clauses)
    def merged(lits):
        # literals may repeat after merging: a literal used twice counts twice -> it must be false for '<=1'/'=1'
        from collections import Counter
        c = Counter(lits); single = [l for l, w in c.items() if w == 1]; multi = [l for l, w in c.items() if w > 1]
        return single, multi
    # (d)
    for (i, j), k in Kc.items():
        if i in R: exactly([y(i, j, g) for g in range(P)], k) if k > 0 else cls.extend([[-y(i, j, g)] for g in range(P)])
    # (a)
    for i in R:
        lits = [y(i, j, g) for j in range(M) if nonzero(i, j) for g in range(P)]
        from collections import Counter
        c = Counter(lits); exp = []
        for l, w in c.items():
            exp.append(l)
            for t in range(w - 1):
                z = pool.id(('dup', l, t)); cls.extend([[-z, l], [z, -l]]); exp.append(z)
        exactly(exp, rowsum)
    # (b)
    for a in range(len(R)):
        for b in range(a, len(R)):
            i, k = R[a], R[b]
            for h in range(P):
                if i == k and h == 0: continue
                lits = [AND(y(i, j, g), y(k, j, g - h)) for j in range(M) if nonzero(i, j) and nonzero(k, j) for g in range(P)]
                single, multi = merged(lits)
                for l in multi: cls.append([-l])
                if not single: cls.append([]); continue
                cls.append(single); atmost1(single)
    # (c) points (j,0) and (j2,yy)
    for j in range(M):
        for j2 in range(j, M):
            for yy in range(P):
                if j == j2 and yy == 0: continue
                lits = []
                for i in R:
                    if not (nonzero(i, j) and nonzero(i, j2)): continue
                    for h in range(P): lits.append(AND(y(i, j, -h), y(i, j2, yy - h)))
                single, multi = merged(lits)
                for l in multi: cls.append([-l])
                if j == j0 or j2 == j0:
                    if not single: cls.append([]); continue
                    cls.append(single)
                atmost1(single)
    # normalisation
    for (r, j) in norm: cls.append([y(r, j, 0)])
    return cls, pool

if __name__ == '__main__':
    from classes7 import load
    C = load(); first, last = int(sys.argv[1]), int(sys.argv[2]); T = float(sys.argv[3]) if len(sys.argv) > 3 else 1e9
    donef = 'pB_done.txt'
    for c in range(first, min(last, len(C))):
        done = {int(l.split()[0]) for l in open(donef)} if os.path.exists(donef) else set()
        if c in done: continue
        t0 = time.time(); cls, pool = make(C[c])
        with Solver(name='cadical195', bootstrap_with=cls) as s:
            r = s.solve()
        st = 'SAT' if r else 'UNSAT'
        line = f'{c} {st} {time.time() - t0:.1f} vars={pool.top} clauses={len(cls)}'
        open(donef, 'a').write(line + '\n'); print(line, flush=True)
