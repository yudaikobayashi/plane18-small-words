# Brute-force control for small parameters (independent of nc.cpp).
# usage: brute.py L K M B T [repsfile outdir]  -> rows, orbits (union-find over explicit group),
# max disjoint compatible set, number of k-sets; if C++ outputs given, compare per-rep results.
import sys, itertools, numpy as np
from math import gcd
L, K, M, B, T = map(int, sys.argv[1:6])
funcs = np.array(list(itertools.product(range(K), repeat=L)), dtype=np.int8)  # code = base-K, first digit most significant
def okB(w):
    for c in range(M):
        for r in range(K):
            if sum(1 for u in range(c, L, M) if w[u] == r) > B: return False
    return True
def auto(w): return tuple(sum(w[u] == w[(u + d) % L] for u in range(L)) for d in range(1, L))
side = [tuple(int(x) for x in w) for w in funcs if okB(w)]
A = {w: auto(w) for w in side}
rows = [(a, b) for a in side for b in side if all(x + y == T for x, y in zip(A[a], A[b]))]
print("rows", len(rows))
idx = {r: i for i, r in enumerate(rows)}
# group generators on rows
par = list(range(len(rows)))
def find(x):
    while par[x] != x:
        par[x] = par[par[x]]; x = par[x]
    return x
def union(a, b):
    a, b = find(a), find(b)
    if a != b: par[a] = b
units = [a for a in range(1, L) if gcd(a, L) == 1]
gens = []
gens.append(lambda r: (tuple((v + 1) % K for v in r[0]), r[1]))  # cycle values side 1
gens.append(lambda r: (tuple((1 if v == 0 else 0 if v == 1 else v) for v in r[0]), r[1]))  # transposition side 1
gens.append(lambda r: (r[0], tuple((v + 1) % K for v in r[1])))
gens.append(lambda r: (r[0], tuple((1 if v == 0 else 0 if v == 1 else v) for v in r[1])))
gens.append(lambda r: (tuple(r[0][(u + 1) % L] for u in range(L)), r[1]))
gens.append(lambda r: (r[0], tuple(r[1][(u + 1) % L] for u in range(L))))
for a in units:
    gens.append(lambda r, a=a: (tuple(r[0][(a * u) % L] for u in range(L)), tuple(r[1][(a * u) % L] for u in range(L))))
gens.append(lambda r: (r[1], r[0]))
for i, r in enumerate(rows):
    for g in gens:
        union(i, idx[g(r)])
orb = {}
for i in range(len(rows)): orb.setdefault(find(i), []).append(i)
print("orbits", len(orb))
# compatibility graph
R = np.array([list(a) + list(b) for a, b in rows], dtype=np.int8)  # n x 2L
n = len(rows)
def compat_vec(i):
    y = R[i]
    dis = np.all(R != y, axis=1)
    ok = dis.copy()
    for d in range(1, L):
        s = np.zeros(n, dtype=np.int32)
        for q in range(2):
            ys = y[q * L:(q + 1) * L]; Z = R[:, q * L:(q + 1) * L]
            Zs = np.roll(Z, -d, axis=1)  # Zs[:,u] = z(u+d)
            s += np.sum(Zs == ys, axis=1)
        ok &= (s == T)
    return ok
adj = [set(np.nonzero(compat_vec(i))[0].tolist()) for i in range(n)]
# sanity: symmetric
assert all(i in adj[j] for i in range(n) for j in adj[i])
cnt = {}
best = [1]
def dfs(cl, cand):
    k = len(cl); cnt[k] = cnt.get(k, 0) + 1; best[0] = max(best[0], k)
    for j in sorted(cand):
        dfs(cl + [j], {c for c in cand if c > j and c in adj[j]})
for i in range(n): dfs([i], {j for j in adj[i] if j > i})
print("max", best[0], "cliques by size", dict(sorted(cnt.items())))
if len(sys.argv) > 7:
    import glob, re
    # per C++ rep: compare nb and clique counts containing rep
    code = lambda w: int(''.join(map(str, w)), K)
    rowsByCode = {(code(a), code(b)): i for i, (a, b) in enumerate(rows)}
    bad = 0; tot = 0
    for fn in glob.glob(sys.argv[7] + '/c_*.txt'):
        for line in open(fn):
            if line.startswith('#'): continue
            p = line.split()
            i = rowsByCode[(int(p[1]), int(p[2]))]
            kv = dict(x.split('=') for x in p[3:] if '=' in x and not x.startswith('ex'))
            # brute: cliques containing i
            c = {}
            def dfs2(cl, cand):
                c[len(cl)] = c.get(len(cl), 0) + 1
                for j in sorted(cand): dfs2(cl + [j], {x for x in cand if x > j and x in adj[j]})
            dfs2([i], set(adj[i]))
            mx = max(c)
            ok = int(kv['nb']) == len(adj[i]) and int(kv['max']) == mx and all(int(kv['k%d' % k]) == c.get(k, 0) for k in range(2, 7))
            tot += 1; bad += (not ok)
            if not ok: print("MISMATCH", line.strip(), c)
    print("compared reps", tot, "mismatches", bad)
