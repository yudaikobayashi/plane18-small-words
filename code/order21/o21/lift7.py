# Implementation A: partial t-symmetric lift over Z_p (p = 7 here, tau-orbits of size 7, 0 included).
# Points (j,g), lines (i,h), g,h in Z_p; line (i,h) = {(j, s+h) : s in S_ij}.  t(j,g) = (cp[j], mult*g),
# t(i,h) = (rp[i], mult*h), hence S_{rp i, cp j} = mult * S_ij.  Variables X(i,j,x) = [x in S_ij], identified
# along t-orbits.  Rows R (t-invariant set) are known: K_ij >= 0 for i in R, all j.
# Constraints (all necessary for a plane):
#  * |S_ij| = K_ij for i in R
#  * rows i,k in R, h in Z_p, (i,k,h) != (i,i,0):  sum_j |S_ij cap (S_kj + h)| = 1   (lines (i,0),(k,h) meet once)
#  * columns j,j2, d in Z_p, (j,j2,d) != (j,j,0):  sum_{i in R} |S_ij cap (S_ij2 + d)| <= 1 (two points on <= 1 line)
#  * units: list of (i,j,x,val)
import sys, json
from collections import Counter
from pysat.card import CardEnc, EncType
from pysat.formula import IDPool

def build(p, mult, K, rp, cp, R, units=()):
    m = len(K[0]); R = sorted(set(R))
    def rep(i, j, x):
        best = c = (i, j, x)
        while True:
            c = (rp[c[0]], cp[c[1]], mult * c[2] % p)
            if c == (i, j, x): return best
            best = min(best, c)
    pool = IDPool(); out = []; seen = set()
    X = lambda i, j, x: pool.id(('x',) + rep(i, j, x % p))
    def add(c):
        k = tuple(sorted(c))
        if k not in seen: seen.add(k); out.append(list(c))
    def card(lits, v, how):
        c = Counter(lits)
        if v == 1:
            for l, w in c.items():
                if w > 1: add([-l])
            single = sorted(l for l, w in c.items() if w == 1)
            if not single:
                if how == 'eq': add([])
                return
            k = ('c', how, tuple(single))
            if k in seen: return
            seen.add(k)
            if how == 'eq': out.append(list(single))
            if len(single) > 1:
                enc = EncType.seqcounter if len(single) > 6 else EncType.pairwise
                out.extend(CardEnc.atmost(single, 1, vpool=pool, encoding=enc).clauses)
            return
        exp = []
        for l, w in c.items():
            exp.append(l)
            for t in range(w - 1):
                z = pool.id(('copy', l, t)); out.extend([[-z, l], [z, -l]]); exp.append(z)
        k = ('c', how, v, tuple(sorted(exp)))
        if k in seen: return
        seen.add(k)
        out.extend(CardEnc.equals(exp, v, vpool=pool, encoding=EncType.seqcounter).clauses)
    def AND(a, b):
        if a == b: return a
        a, b = min(a, b), max(a, b); z = pool.id(('and', a, b))
        if ('ad', z) not in seen: seen.add(('ad', z)); out.extend([[-z, a], [-z, b], [z, -a, -b]])
        return z
    for i in R:
        for j in range(m):
            assert K[i][j] >= 0
            if K[i][j] == 0:
                for x in range(p): add([-X(i, j, x)])
            else: card([X(i, j, x) for x in range(p)], K[i][j], 'eq')
    for a in range(len(R)):
        for b in range(a, len(R)):
            i, k = R[a], R[b]
            for h in range(p):
                if i == k and h == 0: continue
                lits = []
                for j in range(m):
                    if K[i][j] <= 0 or K[k][j] <= 0: continue
                    for x in range(p): lits.append(AND(X(i, j, x), X(k, j, x - h)))
                card(lits, 1, 'eq')
    for j in range(m):
        for j2 in range(j, m):
            for d in range(p):
                if j == j2 and d == 0: continue
                lits = []
                for i in R:
                    if K[i][j] <= 0 or K[i][j2] <= 0: continue
                    for x in range(p): lits.append(AND(X(i, j, x), X(i, j2, x - d)))
                card(lits, 1, 'le')
    for (i, j, x, val) in units: add([X(i, j, x) if val else -X(i, j, x)])
    return out, pool

def write(out, pool, fn):
    with open(fn, 'w') as f:
        f.write(f'p cnf {pool.top} {len(out)}\n')
        for c in out: f.write(' '.join(map(str, c)) + ' 0\n')
    json.dump({v: list(o[1:]) for o, v in pool.obj2id.items() if o[0] == 'x'}, open(fn + '.map', 'w'))

def build2(p, mult, K, rp, cp, R, Cs, units=()):
    """Rows R and columns Cs known (K_ij >= 0 whenever i in R or j in Cs).
    rows i,k both in R: exact over all columns; otherwise <= 1 over j in Cs.
    columns j,j2 both in Cs: exact over all rows; otherwise <= 1 over i in R."""
    m = len(K); R = sorted(set(R)); Cs = sorted(set(Cs)); Rs = set(R); Css = set(Cs)
    known = lambda i, j: i in Rs or j in Css
    def rep(i, j, x):
        best = c = (i, j, x)
        while True:
            c = (rp[c[0]], cp[c[1]], mult * c[2] % p)
            if c == (i, j, x): return best
            best = min(best, c)
    pool = IDPool(); out = []; seen = set()
    X = lambda i, j, x: pool.id(('x',) + rep(i, j, x % p))
    def add(c):
        k = tuple(sorted(c))
        if k not in seen: seen.add(k); out.append(list(c))
    def card(lits, v, how):
        c = Counter(lits)
        if v == 1:
            for l, w in c.items():
                if w > 1: add([-l])
            single = sorted(l for l, w in c.items() if w == 1)
            if not single:
                if how == 'eq': add([])
                return
            k = ('c', how, tuple(single))
            if k in seen: return
            seen.add(k)
            if how == 'eq': out.append(list(single))
            if len(single) > 1:
                enc = EncType.seqcounter if len(single) > 6 else EncType.pairwise
                out.extend(CardEnc.atmost(single, 1, vpool=pool, encoding=enc).clauses)
            return
        exp = []
        for l, w in c.items():
            exp.append(l)
            for t in range(w - 1):
                z = pool.id(('copy', l, t)); out.extend([[-z, l], [z, -l]]); exp.append(z)
        k = ('c', how, v, tuple(sorted(exp)))
        if k in seen: return
        seen.add(k)
        out.extend(CardEnc.equals(exp, v, vpool=pool, encoding=EncType.seqcounter).clauses)
    def AND(a, b):
        if a == b: return a
        a, b = min(a, b), max(a, b); z = pool.id(('and', a, b))
        if ('ad', z) not in seen: seen.add(('ad', z)); out.extend([[-z, a], [-z, b], [z, -a, -b]])
        return z
    for i in range(m):
        for j in range(m):
            if not known(i, j): continue
            assert K[i][j] >= 0, (i, j)
            if K[i][j] == 0:
                for x in range(p): add([-X(i, j, x)])
            else: card([X(i, j, x) for x in range(p)], K[i][j], 'eq')
    for i in range(m):
        for k in range(i, m):
            full = i in Rs and k in Rs
            cols = range(m) if full else Cs
            if not cols: continue
            for h in range(p):
                if i == k and h == 0: continue
                lits = []
                for j in cols:
                    if K[i][j] <= 0 or K[k][j] <= 0: continue
                    for x in range(p): lits.append(AND(X(i, j, x), X(k, j, x - h)))
                card(lits, 1, 'eq' if full else 'le')
    for j in range(m):
        for j2 in range(j, m):
            full = j in Css and j2 in Css
            rows = range(m) if full else R
            if not rows: continue
            for d in range(p):
                if j == j2 and d == 0: continue
                lits = []
                for i in rows:
                    if K[i][j] <= 0 or K[i][j2] <= 0: continue
                    for x in range(p): lits.append(AND(X(i, j, x), X(i, j2, x - d)))
                card(lits, 1, 'eq' if full else 'le')
    for (i, j, x, val) in units: add([X(i, j, x) if val else -X(i, j, x)])
    return out, pool

def build3(p, mult, K, rp, cp, R, fullcols=(), rowsum=None, units=()):
    """Rows R; K_ij for i in R may be None = free (any subset).  rows in R pairwise exact over all columns,
    explicit row sum (rowsum, e.g. n+1) for rows with free cells. Columns in fullcols: all rows with K>0 there are
    in R, so column pairs (j, j2) with j in fullcols are exact over R; other column pairs <= 1 over R."""
    m = len(K[R[0]]); R = sorted(set(R)); FC = set(fullcols)
    def rep(i, j, x):
        best = c = (i, j, x)
        while True:
            c = (rp[c[0]], cp[c[1]], mult * c[2] % p)
            if c == (i, j, x): return best
            best = min(best, c)
    pool = IDPool(); out = []; seen = set()
    X = lambda i, j, x: pool.id(('x',) + rep(i, j, x % p))
    def add(c):
        k = tuple(sorted(c))
        if k not in seen: seen.add(k); out.append(list(c))
    def card(lits, v, how):
        c = Counter(lits)
        if v == 1:
            for l, w in c.items():
                if w > 1: add([-l])
            single = sorted(l for l, w in c.items() if w == 1)
            if not single:
                if how == 'eq': add([])
                return
            k = ('c', how, tuple(single))
            if k in seen: return
            seen.add(k)
            if how == 'eq': out.append(list(single))
            if len(single) > 1:
                enc = EncType.seqcounter if len(single) > 6 else EncType.pairwise
                out.extend(CardEnc.atmost(single, 1, vpool=pool, encoding=enc).clauses)
            return
        exp = []
        for l, w in c.items():
            exp.append(l)
            for t in range(w - 1):
                z = pool.id(('copy', l, t)); out.extend([[-z, l], [z, -l]]); exp.append(z)
        k = ('c', how, v, tuple(sorted(exp)))
        if k in seen: return
        seen.add(k)
        enc = EncType.seqcounter if v <= 2 else EncType.totalizer
        out.extend(CardEnc.equals(exp, v, vpool=pool, encoding=enc).clauses)
    def AND(a, b):
        if a == b: return a
        a, b = min(a, b), max(a, b); z = pool.id(('and', a, b))
        if ('ad', z) not in seen: seen.add(('ad', z)); out.extend([[-z, a], [-z, b], [z, -a, -b]])
        return z
    nz = lambda i, j: K[i][j] is None or K[i][j] > 0
    for i in R:
        for j in range(m):
            if K[i][j] is None: continue
            if K[i][j] == 0:
                for x in range(p): add([-X(i, j, x)])
            else: card([X(i, j, x) for x in range(p)], K[i][j], 'eq')
        if rowsum is not None and any(K[i][j] is None for j in range(m)):
            card([X(i, j, x) for j in range(m) if nz(i, j) for x in range(p)], rowsum, 'eq')
    for a in range(len(R)):
        for b in range(a, len(R)):
            i, k = R[a], R[b]
            for h in range(p):
                if i == k and h == 0: continue
                lits = []
                for j in range(m):
                    if not (nz(i, j) and nz(k, j)): continue
                    for x in range(p): lits.append(AND(X(i, j, x), X(k, j, x - h)))
                card(lits, 1, 'eq')
    for j in range(m):
        for j2 in range(j, m):
            full = j in FC or j2 in FC
            for d in range(p):
                if j == j2 and d == 0: continue
                lits = []
                for i in R:
                    if not (nz(i, j) and nz(i, j2)): continue
                    for x in range(p): lits.append(AND(X(i, j, x), X(i, j2, x - d)))
                card(lits, 1, 'eq' if full else 'le')
    for (i, j, x, val) in units: add([X(i, j, x) if val else -X(i, j, x)])
    return out, pool
