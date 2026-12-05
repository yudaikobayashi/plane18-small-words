# Independent (numpy) recomputation of L0 size and edge count for given Level-2 row-0 reps.
# usage: xcheck_L0.py REPID [REPID ...]
import sys, numpy as np
M = np.arange(6 ** 9); V = np.stack([(M // 6 ** u) % 6 for u in range(9)], axis=1).astype(np.int8)
ok = np.ones(len(V), bool)
for R in range(6):
    for c in range(3):
        ok &= ((V[:, c::3] == R).sum(1) <= 2)
A = np.stack([(V == np.roll(V, -d, axis=1)).sum(1) for d in range(1, 5)], axis=1)
ok &= (A <= 3).all(1)
V = V[ok]; A = A[ok]
reps = [[int(c) for c in l.split()[1]] for l in open('reps2.txt')]
MUL = (1, 2, 4, 5, 7, 8)
def rel(w):
    m = {}; return tuple(m.setdefault(x, len(m)) for x in w)
def scan(v, a): return min(rel([v[(a * u + sh) % 9] for u in range(9)]) for sh in range(9))
def can(x):
    best = None
    for a in MUL:
        p, q = scan(x[:9], a), scan(x[9:], a)
        if q < p: p, q = q, p
        k = p + q
        if best is None or k < best: best = k
    return best
def corr(X, side):  # X: (N,9) ; side: (9,) -> (N,8) c_d = #{u: side[u]==X[u+d]}
    return np.stack([(side[None, :] == np.roll(X, -d, axis=1)).sum(1) for d in range(1, 9)], axis=1)
for rid in map(int, sys.argv[1:]):
    r0 = np.array(reps[rid], np.int8); C0 = can(list(r0))
    keys = []
    for s in range(2):
        side = r0[9 * s:9 * s + 9]
        dis = (V != side[None, :]).all(1)
        idx = np.nonzero(dis)[0]
        f = np.concatenate([A[idx], corr(V[idx], side)], axis=1).astype(np.int64)
        if s == 1: f = 3 - f
        good = ((f >= 0) & (f <= 3)).all(1)
        idx = idx[good]; f = f[good]
        k = (f * (4 ** np.arange(12))[None, :]).sum(1)
        keys.append((idx, k))
    (i0, k0), (i1, k1) = keys
    o = np.argsort(k0); i0, k0 = i0[o], k0[o]
    rows = []
    for j, kk in zip(i1, k1):
        lo, hi = np.searchsorted(k0, kk), np.searchsorted(k0, kk, 'right')
        for i in i0[lo:hi]:
            rows.append(np.concatenate([V[i], V[j]]))
    rows = [x for x in rows if can(list(x)) >= C0]
    n = len(rows); X = np.array(rows, np.int8).reshape(n, 18)
    edges = 0
    for i in range(n):
        Y = X[i + 1:]
        m = (Y != X[i][None, :]).all(1)
        Y = Y[m]
        c = np.zeros((len(Y), 8), int)
        for s in range(2):
            c += corr(Y[:, 9 * s:9 * s + 9], X[i][9 * s:9 * s + 9])
        edges += int((c == 3).all(1).sum())
    print('rep', rid, 'L0', n, 'edges', edges, flush=True)
