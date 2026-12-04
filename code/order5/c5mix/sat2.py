"""sat2.py -- implementation 2 (c5mix): level B as a CNF built from the explicit net (net.from_rows of the
F/M rows), NOT from the row-count formulas of c5mix.cpp.
Unknowns X[w][b]: base point tau_w (w = 0..p, all in the base T class) lies on block b (all blocks).
Constraints (net axioms, H-invariance by construction: g.tau_w lies on b  iff  X[w][g^-1 b]):
  - each tau_w on exactly one block of each block class
  - tau_w and every explicit F/M point share exactly 3 blocks
  - tau_w and g.tau_w' share 0 blocks if g = e (same class), else 3   (all w <= w', g; skip w = w', g = e)
  - labelling (optional, flag SB): tau_w on Rf_w for w < 3
modes:
  python sat2.py count p levelA.txt line [SB]        -- count all solutions with pysat (small p)
  python sat2.py cnf p levelA.txt line out.cnf [SB]  -- write DIMACS
"""
import sys
from pysat.formula import CNF, IDPool
from pysat.card import CardEnc, EncType
import os
ENC1 = EncType.seqcounter
ENCK = {"tot": EncType.totalizer, "seq": EncType.seqcounter, "card": EncType.cardnetwrk}[os.environ.get("ENCK", "tot")]
from net import from_rows, parse_levelA, compose, power


def build(p, s1, s2, phM, SB=True):
    N = from_rows(p, s1, s2, phM, [])
    NH = 3 * p
    B = N.B
    GB = []
    for c in range(3):
        for a in range(p):
            GB.append(compose(power(N.hb, a), power(N.jb, c)))
    GBinv = []
    for P in GB:
        Q = [0] * B
        for b in range(B): Q[P[b]] = b
        GBinv.append(Q)
    pool = IDPool(); cnf = CNF()
    W = p + 1
    ROWS = [int(c) for c in os.environ['ROWS']] if os.environ.get('ROWS') else list(range(W))
    X = {w: [pool.id(('X', w, b)) for b in range(B)] for w in ROWS}
    classes = {}
    for b in range(B): classes.setdefault(N.bcls[b], []).append(b)
    def eq(lits, k):
        if k == 0:
            for l in lits: cnf.append([-l])
        else:
            cnf.extend(CardEnc.equals(lits, k, vpool=pool, encoding=ENC1 if k == 1 else ENCK).clauses)
    for w in ROWS:
        for K, bl in classes.items(): eq([X[w][b] for b in bl], 1)
        for y in range(N.P):
            eq([X[w][b] for b in sorted(N.onpt[y])], 3)
    for w in ROWS:
        for w2 in [u for u in ROWS if u >= w]:
            for g in range(NH):
                if w == w2 and g == 0: continue
                lits = []
                for b in range(B):
                    u, v = X[w][b], X[w2][GBinv[g][b]]
                    t = pool.id(('and', w, w2, g, b))
                    cnf.extend([[-t, u], [-t, v], [t, -u, -v]])
                    lits.append(t)
                eq(lits, 0 if g == 0 else 3)
    if SB:
        for w in [u for u in ROWS if u < 3]:
            cnf.append([X[w][w]])   # block index w = ('Rf', w) in from_rows
    return N, X, pool, cnf


if __name__ == '__main__':
    mode, p, fn, line = sys.argv[1], int(sys.argv[2]), sys.argv[3], int(sys.argv[4])
    L = [l for l in open(fn) if l.strip()][line]
    s1, s2, phM = parse_levelA(L, p)
    if mode == 'count':
        SB = (sys.argv[5] != '0') if len(sys.argv) > 5 else True
        N, X, pool, cnf = build(p, s1, s2, phM, SB)
        from pysat.solvers import Solver
        S = Solver(name='cadical153', bootstrap_with=cnf.clauses)
        allx = [v for row in X.values() for v in row]
        n = 0
        while S.solve():
            m = set(l for l in S.get_model() if l > 0)
            n += 1
            S.add_clause([-v if v in m else v for v in allx])
        print('COUNT p=%d line=%d SB=%d solutions=%d' % (p, line, SB, n))
    elif mode == 'cnf':
        SB = (sys.argv[6] != '0') if len(sys.argv) > 6 else True
        N, X, pool, cnf = build(p, s1, s2, phM, SB)
        cnf.to_file(sys.argv[5])
        print('wrote', sys.argv[5], 'vars', pool.top, 'clauses', len(cnf.clauses))
