# Partial symmetric lift (implementation A, partial version of symlift.py):
# cells (i,j) with i in R or j in Cs are variables (their K_ij must be known; others may be -1).
#  - i in R: row partition exact; row pairs (i,k) with both in R exact; with k not in R: over j in Cs, <= 1
#  - j in Cs: column partition exact; column pairs within Cs exact; with j' not in Cs: over i in R, <= 1
#  - pairs of rows both outside R: over j in Cs, <= 1; pairs of columns both outside Cs: over i in R, <= 1
# symmetry S_{rp i, cp j} = mult S_ij; R and Cs must be t-invariant.  Normalisation: 1 in S_{i0 j0} (first
# variable cell with K>0 in the first row of R) -- valid since u in Z_p^* commutes with the symmetry.
import sys, json
from collections import Counter
from pysat.card import CardEnc, EncType
from pysat.formula import IDPool

def build(p, mult, K, rp, cp, R, Cs, norm=True):
    m = len(K); D = range(1, p); R = set(R); Cs = set(Cs)
    known = lambda i, j: i in R or j in Cs
    def rep(i, j, x):
        best = c = (i, j, x)
        while True:
            c = (rp[c[0]], cp[c[1]], mult * c[2] % p)
            if c == (i, j, x): return best
            best = min(best, c)
    pool = IDPool(); seen = set(); out = []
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
            assert K[i][j] >= 0
            if K[i][j] == 0:
                for x in D: add([-X(i, j, x)])
            else: card([X(i, j, x) for x in D], K[i][j], 'eq')
    for i in R:
        for x in D: card([X(i, j, x) for j in range(m) if K[i][j] > 0], 1, 'eq')
    for j in Cs:
        for x in D: card([X(i, j, x) for i in range(m) if K[i][j] > 0], 1, 'eq')
    for j in range(m):
        if j in Cs: continue
        for x in D: card([X(i, j, x) for i in R if K[i][j] > 0], 1, 'le')
    for i in range(m):
        if i in R: continue
        for x in D: card([X(i, j, x) for j in Cs if K[i][j] > 0], 1, 'le')
    for i in range(m):
        for k in range(i, m):
            full = i in R and k in R
            cols = range(m) if full else Cs
            if i not in R and k not in R and not Cs: continue
            for d in D:
                lits = []
                for j in cols:
                    if not (known(i, j) and known(k, j)) or K[i][j] <= 0 or K[k][j] <= 0: continue
                    for x in D:
                        y = (x - d) % p
                        if y: lits.append(AND(X(i, j, x), X(k, j, y)))
                card(lits, 1, 'eq' if full else 'le')
    for j in range(m):
        for j2 in range(j, m):
            full = j in Cs and j2 in Cs
            rows = range(m) if full else R
            for d in D:
                lits = []
                for i in rows:
                    if not (known(i, j) and known(i, j2)) or K[i][j] <= 0 or K[i][j2] <= 0: continue
                    for x in D:
                        y = (x - d) % p
                        if y: lits.append(AND(X(i, j, x), X(i, j2, y)))
                card(lits, 1, 'eq' if full else 'le')
    if norm:
        i0 = min(R) if R else next(i for i in range(m) if any(K[i][j] > 0 for j in Cs))
        j0 = next(j for j in range(m) if known(i0, j) and K[i0][j] > 0); add([X(i0, j0, 1)])
    return out, pool

def write(out, pool, fn):
    with open(fn, 'w') as f:
        f.write(f'p cnf {pool.top} {len(out)}\n')
        for c in out: f.write(' '.join(map(str, c)) + ' 0\n')
    json.dump({v: list(o[1:]) for o, v in pool.obj2id.items() if o[0] == 'x'}, open(fn + '.map', 'w'))
