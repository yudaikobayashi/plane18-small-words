# Independent encoding (o57check) of the fixed-row sub-problem of a symmetric lift.
# Setting: modulus p (prime), multiplier k (t sigma t^-1 = sigma^k), rows = t-fixed line orbits,
# columns grouped into pi-orbits (rep j0, length c): S_{i, pi^m j0} = k^m S_{i,j0}, and S_{i,j0} = k^c S_{i,j0}.
# Variables: v[i][o][u] for each <k^c>-orbit u of Z_p^*  (membership of u in S_{i, rep of column orbit o}).
# Constraints (necessary for a plane with sigma-orbit labels normalised so that l-meet / P-line labels are 0):
#   row partition: for each fixed row i, g != 0: exactly one column j with g in S_ij; 0 never in S
#   |S_ij| = K_ij
#   row pair (i,i'), i<i': for every D: sum_j #{(a,b) in S_ij x S_i'j, a-b=D} = 1 if D!=0, 0 if D=0
#   row i with itself: for D != 0: that count = 1
#   column partition (partial): each g != 0 in at most one S_ij over the fixed rows
#   column pair (j,j') (j<=j'): for D: sum over fixed rows of #{a in S_ij, b in S_ij', a-b=D} <= 1, and <= 0 if D=0, j!=j'
# No symmetry breaking (multiplier normalisation is optional, off by default).
from collections import Counter
from pysat.formula import IDPool
from pysat.card import CardEnc, EncType

def build(p, k, nrows, corbits, Kval, norm=False):
    """corbits: list of orbit lengths c; Kval[i][o] = |S_{i, any column of orbit o}|."""
    pool = IDPool(); cl = []
    inv = lambda x: pow(x, p - 2, p)
    cols = [(o, m) for o, c in enumerate(corbits) for m in range(c)]
    orbid = {}
    for o, c in enumerate(corbits):
        kc = pow(k, c, p); assert kc != 0
        seen = {}
        for g in range(1, p):
            if g in seen: continue
            x = g; orb = []
            while x not in orb: orb.append(x); x = x * kc % p
            for x in orb: seen[x] = min(orb)
        orbid[o] = seen
    size = {o: Counter(orbid[o].values()) for o in orbid}
    def mem(i, col, g):
        o, m = col
        g = g % p
        if g == 0: return None
        h = g * pow(inv(k), m, p) % p
        return pool.id(('v', i, o, orbid[o][h]))
    def card(lits, lo, hi):
        lits = [l for l in lits if l is not None]
        c = Counter(lits); ex = []
        for l, w in c.items():
            if w > hi: cl.append([-l])
            else: ex += [l] * w
        # expand duplicated literals with copies
        uniq = []; cnt = Counter()
        for l in ex:
            if cnt[l]:
                z = pool.id(('cp', l, cnt[l])); cl.append([-z, l]); cl.append([z, -l]); uniq.append(z)
            else: uniq.append(l)
            cnt[l] += 1
        if lo > len(uniq): cl.append([]); return
        if not uniq: return
        if hi < len(uniq):
            if hi == 0:
                for l in uniq: cl.append([-l])
            else:
                cl.extend(CardEnc.atmost(uniq, hi, vpool=pool, encoding=EncType.totalizer).clauses)
        if lo > 0:
            if lo == 1: cl.append(list(uniq))
            else: cl.extend(CardEnc.atleast(uniq, lo, vpool=pool, encoding=EncType.totalizer).clauses)
    andc = {}
    def AND(a, b):
        if a is None or b is None: return None
        if a == b: return a
        key = (min(a, b), max(a, b))
        if key not in andc:
            z = pool.id(('and',) + key); andc[key] = z
            cl.extend([[-z, a], [-z, b], [z, -a, -b]])
        return andc[key]
    # sizes
    for i in range(nrows):
        for o, c in enumerate(corbits):
            s = set(size[o].values()); assert len(s) == 1; s = s.pop()
            assert Kval[i][o] % s == 0, (i, o, Kval[i][o], s)
            vs = [pool.id(('v', i, o, u)) for u in sorted(size[o])]
            n = Kval[i][o] // s
            card(vs, n, n)
    # row partition
    for i in range(nrows):
        for g in range(1, p):
            card([mem(i, col, g) for col in cols], 1, 1)
    # row pairs
    for i in range(nrows):
        for i2 in range(i, nrows):
            for D in range(p):
                if i == i2 and D == 0: continue
                t = []
                for col in cols:
                    for a in range(1, p):
                        b = (a - D) % p
                        if b == 0: continue
                        t.append(AND(mem(i, col, a), mem(i2, col, b)))
                v = 0 if D == 0 else 1
                card(t, v, v)
    # column partition (partial)
    for col in cols:
        for g in range(1, p):
            card([mem(i, col, g) for i in range(nrows)], 0, 1)
    # column pairs (partial)
    for x in range(len(cols)):
        for y in range(x, len(cols)):
            for D in range(p):
                if x == y and D == 0: continue
                t = []
                for i in range(nrows):
                    for a in range(1, p):
                        b = (a - D) % p
                        if b == 0: continue
                        t.append(AND(mem(i, cols[x], a), mem(i, cols[y], b)))
                card(t, 0, 0 if D == 0 else 1)
    if norm:  # multiplier normalisation: some element of S_{0,o0} can be taken = 1 (u commutes with k)
        o0 = next(o for o in range(len(corbits)) if Kval[0][o] > 0)
        cl.append([mem(0, (o0, 0), 1)])
    return cl, pool, mem, cols
