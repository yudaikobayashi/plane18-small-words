"""Validation in order 9 (agents/w26_sym.md): stabilizers of weight-14 words (Fano pairs) of C_3^perp.
For a plane of order 9 (A[line, point]), list Fano pairs, and for a sample of words compute all collineations g
with g(S+) = S+, g(S-) = S- (and those with g(S+) = S-, i.e. g(w) = -w). For each element of prime order report
the fixed structure and check the order-9 analogue of the hand argument for order 18:
  order 3 -> flag type F_k with k in {4,7}, P+,P- on the axis l, centre Q outside S with alpha_Q = 1, ...
usage: python w26_sym_hughes.py hughes9.npy|PG9|HALL|DHALL [nsample]
"""
import sys, itertools, random
from collections import Counter, defaultdict
import numpy as np
from td_minwt import get_plane, lines_of
from inv3_planes import is_plane

arg = sys.argv[1]
nsample = int(sys.argv[2]) if len(sys.argv) > 2 else 40
A = np.load(arg) if arg.endswith('.npy') else get_plane(arg)[0]
A = A.astype(np.int8)
n = 9
assert is_plane(A, n)
N = A.shape[0]
L = lines_of(A)
LT = -np.ones((N, N), dtype=np.int32)          # line through two points
for j, l in enumerate(L):
    for p in l:
        for r in l:
            if p != r:
                LT[p, r] = j
Pinc = [list(np.nonzero(A[:, i])[0]) for i in range(N)]
MEET = -np.ones((N, N), dtype=np.int32)        # point on two lines
for i in range(N):
    for j in Pinc[i]:
        for k in Pinc[i]:
            if j != k:
                MEET[j, k] = i

# ---- Fano subplanes and pairs (as in w26_fano9.py)
fanos = set()
for p0 in range(N):
    for p1 in range(p0 + 1, N):
        l01 = LT[p0, p1]
        for p2 in range(p1 + 1, N):
            if A[l01, p2]:
                continue
            for p3 in range(p2 + 1, N):
                if A[l01, p3] or A[LT[p0, p2], p3] or A[LT[p1, p2], p3]:
                    continue
                d1 = MEET[LT[p0, p1], LT[p2, p3]]
                d2 = MEET[LT[p0, p2], LT[p1, p3]]
                d3 = MEET[LT[p0, p3], LT[p1, p2]]
                if LT[d1, d2] >= 0 and A[LT[d1, d2], d3]:
                    fanos.add(frozenset((p0, p1, p2, p3, d1, d2, d3)))
fanos = list(fanos)
V = np.zeros((len(fanos), N), dtype=np.int8)
for i, F in enumerate(fanos):
    V[i, list(F)] = 1
S3 = (V.astype(np.int32) @ A.T.astype(np.int32)) % 3
groups = defaultdict(list)
for i in range(len(fanos)):
    groups[S3[i].tobytes()].append(i)
pairs = [(i, j) for g in groups.values() for i, j in itertools.combinations(g, 2) if not (fanos[i] & fanos[j])]
print(f'{arg}: {len(fanos)} Fano subplanes, {len(pairs)} Fano pairs', flush=True)
if not pairs:
    sys.exit()


def fano_auts(F):
    F = sorted(F)
    blocks = [frozenset(F[a] for a in t) for t in itertools.combinations(range(7), 3)
              if LT[F[t[0]], F[t[1]]] == LT[F[t[0]], F[t[2]]]]
    assert len(blocks) == 7
    bs = set(blocks)
    out = []
    for perm in itertools.permutations(F):
        m = dict(zip(F, perm))
        if all(frozenset(m[x] for x in b) in bs for b in blocks):
            out.append(m)
    return out


def extend(pm):
    """extend a partial point map to a collineation by closure; return (pt map array, line map array) or None"""
    P = -np.ones(N, dtype=np.int64)
    Lm = -np.ones(N, dtype=np.int64)
    for a, b in pm.items():
        P[a] = b
    changed = True
    while changed:
        changed = False
        mp = np.nonzero(P >= 0)[0]
        for a, b in itertools.combinations(mp, 2):
            l = LT[a, b]
            im = LT[P[a], P[b]]
            if Lm[l] < 0:
                Lm[l] = im
                changed = True
            elif Lm[l] != im:
                return None
        ml = np.nonzero(Lm >= 0)[0]
        for a, b in itertools.combinations(ml, 2):
            p = MEET[a, b]
            im = MEET[Lm[a], Lm[b]]
            if P[p] < 0:
                P[p] = im
                changed = True
            elif P[p] != im:
                return None
        if (P >= 0).all() and (Lm >= 0).all():
            break
    if not ((P >= 0).all() and (Lm >= 0).all()):
        return None
    if len(set(P.tolist())) != N or len(set(Lm.tolist())) != N:
        return None
    # verify
    for j in range(N):
        if not all(A[Lm[j], P[p]] for p in L[j]):
            return None
    return P, Lm


def stabilizer(Sp, Sm, swap=False):
    Ap, Am = fano_auts(Sp), fano_auts(Sm)
    res = []
    if not swap:
        for mp in Ap:
            for mm in Am:
                d = dict(mp); d.update(mm)
                r = extend(d)
                if r is not None:
                    res.append(r)
    else:  # maps S+ -> S-, S- -> S+: compose with one bijection
        Sp_s, Sm_s = sorted(Sp), sorted(Sm)
        # find all isomorphisms Sp->Sm: fix one bijection f0 respecting blocks, compose with auts of Sm
        Bp = [frozenset(t) for t in itertools.combinations(Sp_s, 3) if LT[t[0], t[1]] == LT[t[0], t[2]]]
        Bm = set(frozenset(t) for t in itertools.combinations(Sm_s, 3) if LT[t[0], t[1]] == LT[t[0], t[2]])
        f0 = None
        for perm in itertools.permutations(Sm_s):
            m = dict(zip(Sp_s, perm))
            if all(frozenset(m[x] for x in b) in Bm for b in Bp):
                f0 = m
                break
        isoPM = [{x: a[f0[x]] for x in Sp_s} for a in Am]
        isoMP = [{y: x for x, y in m.items()} for m in isoPM]
        for m1 in isoPM:
            for m2 in isoMP:
                d = dict(m1); d.update(m2)
                r = extend(d)
                if r is not None:
                    res.append(r)
    return res


def perm_order(P):
    k, Q = 1, P.copy()
    while not (Q == np.arange(N)).all():
        Q = P[Q]
        k += 1
    return k


def fixed_structure(P, Lm):
    fp = [i for i in range(N) if P[i] == i]
    fl = [j for j in range(N) if Lm[j] == j]
    return fp, fl


random.seed(1)
sample = random.sample(pairs, min(nsample, len(pairs)))
stat = Counter()
checks = Counter()
for (i, j) in sample:
    Sp, Sm = fanos[i], fanos[j]
    S = Sp | Sm
    st = stabilizer(Sp, Sm)
    sw = stabilizer(Sp, Sm, swap=True)
    orders = Counter(perm_order(P) for P, _ in st)
    stat[(len(st), len(sw), tuple(sorted(orders.items())))] += 1
    blocksP = [l for l in range(N) if len(set(L[l]) & Sp) == 3]
    blocksM = [l for l in range(N) if len(set(L[l]) & Sm) == 3]
    for P, Lm in st:
        if perm_order(P) != 3:
            continue
        fp, fl = fixed_structure(P, Lm)
        k = len(fp)
        # flag type? all fixed points on one fixed line, all fixed lines through one fixed point
        axis = [l for l in fl if all(A[l, p] for p in fp)]
        centre = [p for p in fp if all(A[l, p] for l in fl)]
        typ = f'F{k}' if axis and centre and len(fl) == k else f'other({k}pts,{len(fl)}lines)'
        Pp = [p for p in fp if p in Sp]
        Pm = [p for p in fp if p in Sm]
        ok = typ in ('F4', 'F7') and len(Pp) == 1 and len(Pm) == 1
        if ok:
            ell = axis[0]
            Q = centre[0]
            ok &= ell == LT[Pp[0], Pm[0]] and Q not in S
            alphaQ = sum(1 for l in blocksP if A[l, Q])
            ok &= alphaQ == 1
            fb = [l for l in blocksP if Lm[l] == l] + [l for l in blocksM if Lm[l] == l]
            ok &= len(fb) == 2 and all(A[l, Q] for l in fb)
            # alpha of other fixed points on ell: must be 0 (alpha <= 1 in order 9, alpha = 0 mod 3)
            others = [p for p in fp if p not in S and p != Q]
            al = [sum(1 for l in blocksP if A[l, p]) for p in others]
            ok &= all(a == 0 for a in al)
        checks[(typ, ok)] += 1
print('sample of', len(sample), 'words: (|Stab(w)|, #{g: g(w)=-w}, element orders) ->', dict(stat))
print('order-3 elements fixing w: (fixed-structure type, prediction holds) ->', dict(checks))
