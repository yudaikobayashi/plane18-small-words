# Implementation A: CNF for the Z_p lift of an orbit matrix K with a normalising element t:
#   S_ij subset of Z_p \ {0}, |S_ij| = K_ij; rows and columns partition Z_p^*;
#   row pairs (i,k) (i=k incl.) and column pairs: every d != 0 occurs exactly once as a difference;
#   symmetry  S_{rp(i), cp(j)} = mult * S_ij   (variables identified along t-orbits).
# Optional multiplier normalisation (u in Z_p^*, which commutes with mult): 1 in S_{i0,j0} for the first
# nonzero cell (i0,j0) of row i0 = first row, only used when p is prime.
# usage: symlift.py in.json out.cnf [nonorm]   (in.json: p, mult, K, rowperm, colperm)
#        writes out.cnf and out.cnf.map (json: var -> (i,j,x) representative)
import sys, json
from pysat.card import CardEnc, EncType
from pysat.formula import IDPool

def build(p, mult, K, rp, cp, norm=True):
    m = len(K); D = [x for x in range(1, p)]
    def tmap(i, j, x): return rp[i], cp[j], mult * x % p
    def rep(i, j, x):
        best = (i, j, x); c = (i, j, x)
        while True:
            c = tmap(*c)
            if c == (i, j, x): break
            best = min(best, c)
        return best
    pool = IDPool(); cls = set(); out = []
    def X(i, j, x): return pool.id(('x',) + rep(i, j, x % p))
    def add(c):
        key = tuple(sorted(c))
        if key not in cls: cls.add(key); out.append(list(c))
    def card(lits, v, how):
        from collections import Counter
        c = Counter(lits)
        if v == 1 and how == 'eq':
            for l, w in c.items():
                if w > 1: add([-l])
            single = sorted(l for l, w in c.items() if w == 1)
            if not single: add([]); return
            key = ('card1', tuple(single))
            if key in cls: return
            cls.add(key); out.append(list(single))
            enc = EncType.seqcounter if len(single) > 6 else EncType.pairwise
            for cl in CardEnc.atmost(single, 1, vpool=pool, encoding=enc).clauses: out.append(cl)
            return
        card_mult(lits, v, pool, out, cls)
    def AND(a, b):
        a, b = min(a, b), max(a, b)
        z = pool.id(('and', a, b))
        if ('anddef', z) not in cls:
            cls.add(('anddef', z)); out.extend([[-z, a], [-z, b], [z, -a, -b]])
        return z
    # repeated literal in an AND (a == b) can happen only when the two incidences coincide; excluded below
    for i in range(m):
        for j in range(m):
            if K[i][j] == 0:
                for x in D: add([-X(i, j, x)])
            else:
                lits = [X(i, j, x) for x in D]
                # lits may repeat (t-orbit inside the cell); cardinality must count with multiplicity
                card_mult(lits, K[i][j], pool, out, cls)
        for x in D: card([X(i, j, x) for j in range(m) if K[i][j]], 1, 'eq')
    for j in range(m):
        for x in D: card([X(i, j, x) for i in range(m) if K[i][j]], 1, 'eq')
    for i in range(m):
        for k in range(i, m):
            for d in D:
                lits = []
                for j in range(m):
                    if not (K[i][j] and K[k][j]): continue
                    for x in D:
                        y = (x - d) % p
                        if y == 0: continue
                        a, b = X(i, j, x), X(k, j, y)
                        lits.append(a if a == b else AND(a, b))
                card(lits, 1, 'eq')
    for j in range(m):
        for j2 in range(j, m):
            for d in D:
                lits = []
                for i in range(m):
                    if not (K[i][j] and K[i][j2]): continue
                    for x in D:
                        y = (x - d) % p
                        if y == 0: continue
                        a, b = X(i, j, x), X(i, j2, y)
                        lits.append(a if a == b else AND(a, b))
                card(lits, 1, 'eq')
    if norm:
        j0 = next(j for j in range(m) if K[0][j]); add([X(0, j0, 1)])
    return out, pool

def card_mult(lits, v, pool, out, cls):
    # sum over the multiset lits equals v: group equal literals (weights) -> use pseudo-boolean via expansion
    from collections import Counter
    c = Counter(lits)
    if all(w == 1 for w in c.values()):
        for cl in CardEnc.equals(list(c), v, vpool=pool, encoding=EncType.seqcounter).clauses: out.append(cl)
        return
    # weights: duplicate the literal w times through fresh equivalent copies
    exp = []
    for l, w in c.items():
        exp.append(l)
        for _ in range(w - 1):
            z = pool.id(('copy', l, len(exp))); out.extend([[-z, l], [z, -l]]); exp.append(z)
    for cl in CardEnc.equals(exp, v, vpool=pool, encoding=EncType.seqcounter).clauses: out.append(cl)

if __name__ == '__main__':
    d = json.load(open(sys.argv[1])); norm = 'nonorm' not in sys.argv
    out, pool = build(d['p'], d['mult'], d['K'], d['rowperm'], d['colperm'], norm)
    nv = pool.top
    with open(sys.argv[2], 'w') as f:
        f.write(f'p cnf {nv} {len(out)}\n')
        for c in out: f.write(' '.join(map(str, c)) + ' 0\n')
    mp = {v: list(o[1:]) for o, v in pool.obj2id.items() if o[0] == 'x'}
    json.dump(mp, open(sys.argv[2] + '.map', 'w'))
    print('vars', nv, 'clauses', len(out), 'xvars', len(mp))
