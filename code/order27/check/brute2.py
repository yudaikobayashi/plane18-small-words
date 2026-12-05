# Control 2 (numpy, independent of nc.cpp): explicit list of ALL admissible rows,
# direct vectorised compatibility test against each C++ representative, clique
# search in that neighbourhood, compare with C++ per-rep output.
# usage: brute2.py L K M B T cppdir [maxreps]
import sys, glob, itertools, numpy as np
L, K, M, B, T = map(int, sys.argv[1:6]); cdir = sys.argv[6]; maxreps = int(sys.argv[7]) if len(sys.argv) > 7 else 10**9
F = np.array(list(itertools.product(range(K), repeat=L)), dtype=np.int8)
ok = np.ones(len(F), bool)
for c in range(M):
    cols = F[:, c::M]
    for r in range(K):
        ok &= (cols == r).sum(1) <= B
F = F[ok]
A = np.stack([(F == np.roll(F, -d, axis=1)).sum(1) for d in range(1, L)], 1)
# rows: pairs with A1 + A2 = T
keys = {}
for i, a in enumerate(map(tuple, A)): keys.setdefault(a, []).append(i)
I1, I2 = [], []
for a, lst in keys.items():
    b = tuple(T - x for x in a)
    if b in keys:
        l1 = np.array(lst); l2 = np.array(keys[b])
        I1.append(np.repeat(l1, len(l2))); I2.append(np.tile(l2, len(l1)))
I1 = np.concatenate(I1); I2 = np.concatenate(I2)
print("rows", len(I1), flush=True)
R = np.concatenate([F[I1], F[I2]], 1)  # n x 2L
def compat(y, Z):
    m = np.all(Z != y, axis=1)
    idx = np.nonzero(m)[0]; Zc = Z[idx]
    good = np.ones(len(idx), bool)
    for d in range(1, L):
        s = np.zeros(len(idx), np.int32)
        for q in range(2):
            s += (np.roll(Zc[:, q * L:(q + 1) * L], -d, axis=1) == y[q * L:(q + 1) * L]).sum(1)
        good &= s == T
    return idx[good]
def dec(c):
    w = []
    for _ in range(L): w.append(c % K); c //= K
    return w[::-1]
bad = tot = 0
for fn in sorted(glob.glob(cdir + '/c_*.txt')):
    for line in open(fn):
        if line.startswith('#') or tot >= maxreps: continue
        p = line.split(); x = np.array(dec(int(p[1])) + dec(int(p[2])), np.int8)
        kv = dict(t.split('=', 1) for t in p[3:])
        nb = compat(x, R); Nb = R[nb]
        adj = [set(compat(Nb[i], Nb).tolist()) for i in range(len(Nb))]
        c = {1: 1}
        def dfs(k, cand):
            for j in sorted(cand):
                c[k + 1] = c.get(k + 1, 0) + 1
                dfs(k + 1, {t for t in cand if t > j and t in adj[j]})
        dfs(1, set(range(len(Nb))))
        res = (len(nb), max(c), [c.get(k, 0) for k in range(2, 7)])
        cpp = (int(kv['nb']), int(kv['max']), [int(kv['k%d' % k]) for k in range(2, 7)])
        tot += 1; bad += res != cpp
        print("rep", p[0], "brute", res, "cpp", cpp, "OK" if res == cpp else "MISMATCH", flush=True)
print("compared", tot, "mismatches", bad)
