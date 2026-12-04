# Enumerate the fixed-row block of K for 7:3, flag type f=7 (see o21.md, hand part H3).
# Fixed rows: i0 = l (row 0) and the 6 other fixed lines through P (rows 1..6).
# Columns: fixed col j0 (P's orbit), fixed cols 1..6, 14 column 3-cycle blocks (value a_i(beta) on each).
# Row 0: fixed part all 1, blocks a0 = (2,1,1,0..0).
# Row i>=1: x_{j0} = 1 and either A: other fixed 0, blocks {one 2, four 1}, a.a0 = 2
#                              or B: one fixed col c(i) in 1..6 has 3, blocks five 1, a.a0 = 1
# pairs i,k>=1: blocks a_i.a_k = 2, c injective.
# column conditions (necessary): per block sum_i a_i^2 <= 7, sum_i a_i <= 7; a0(b)+3 a_{c^-1 j}(b) <= 7.
import itertools, sys
NB = 14
a0 = [2, 1, 1] + [0] * (NB - 3)
def dot(u, v): return sum(x * y for x, y in zip(u, v))
cands = []
for twos in range(NB):
    for ones in itertools.combinations([b for b in range(NB) if b != twos], 4):
        v = [0] * NB; v[twos] = 2
        for b in ones: v[b] = 1
        if dot(v, a0) == 2: cands.append(('A', tuple(v)))
for ones in itertools.combinations(range(NB), 5):
    v = [0] * NB
    for b in ones: v[b] = 1
    if dot(v, a0) == 1: cands.append(('B', tuple(v)))
print('candidates', len(cands), file=sys.stderr)
sols = []
def okblocks(rows):
    for b in range(NB):
        col = [r[b] for r in rows]
        if sum(x * x for x in col) > 7 or sum(col) > 7: return False
    return True
def canon(rows):  # rows: list of (type, c or None, v) for rows 1..6
    best = None
    for perm in itertools.permutations(range(len(rows))):
        R = [rows[p] for p in perm]
        # relabel fixed columns by first appearance
        lab = {}; cs = []
        for t, c, v in R:
            if c is not None:
                lab.setdefault(c, len(lab)); cs.append(lab[c])
            else: cs.append(-1)
        cols = [tuple([a0[b]] + [r[2][b] for r in R]) for b in range(NB)]
        key = (tuple(t for t, c, v in R), tuple(cs), (cols[0],) + tuple(sorted(cols[1:3])) + tuple(sorted(cols[3:])))
        # note: block 0 is the unique 2 of a0; blocks 1,2 the 1's of a0; rest free
        if best is None or key < best: best = key
    return best
seen = set(); out = []
def rec(rows, used, ncs):
    if len(rows) == 6:
        k = canon(rows)
        if k not in seen:
            seen.add(k); out.append(k)
        return
    for t, v in cands:
        # orderly-ish: blocks >=3 introduced consecutively
        hi = max([b for b in range(3, NB) if v[b]], default=2)
        newb = [b for b in range(3, NB) if v[b] and b >= used]
        if newb and newb != list(range(used, used + len(newb))): continue
        if any(dot(v, r[2]) != 2 for r in rows): continue
        nu = max(used, max(newb) + 1) if newb else used
        if t == 'A':
            R2 = rows + [(t, None, v)]
            if okblocks([a0] + [r[2] for r in R2]): rec(R2, nu, ncs)
        else:
            for c in range(min(ncs + 1, 6)):   # fixed cols labelled in order of first use
                if any(r[1] == c for r in rows): continue
                if any(a0[b] + 3 * v[b] > 7 for b in range(NB)): continue
                R2 = rows + [(t, c, v)]
                if okblocks([a0] + [r[2] for r in R2]): rec(R2, nu, max(ncs, c + 1))
rec([], 3, 0)
print('classes', len(out))
with open('fa7_classes.txt', 'w') as f:
    for k in out: f.write(repr(k) + '\n')
