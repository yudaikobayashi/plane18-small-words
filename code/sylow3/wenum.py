# Third independent enumeration of admissible subgroups of the Sylow 3-subgroup of S18
# (W x W, W = C3 wr C3), conjugacy under N = (W x W) : swap.
# Admissible: order-3 elements have 2,4,5 or 6 three-cycles; order-9 elements have a
# fixed-point-free cube.  Representation: permutations as numpy int8 rows (no index tables
# for W shared with wxw.py / sub2.py).
import itertools, sys, pickle, numpy as np
from collections import Counter

def close(gens):
    e = tuple(range(18)); G = {e}; fr = [e]
    while fr:
        nf = []
        for x in fr:
            for g in gens:
                y = tuple(g[i] for i in x)   # g o x
                if y not in G: G.add(y); nf.append(y)
        fr = nf
    return G

# generators of W on block {0..8} (points 3b+i): rotate inside block 0, and rotate blocks
r0 = list(range(18)); r0[0], r0[1], r0[2] = 1, 2, 0
top = list(range(18))
for i in range(9): top[i] = (i + 3) % 9
r0b = [x for x in range(18)]
for i in range(9): r0b[9 + i] = 9 + r0[i] if r0[i] < 9 else 9 + i
topb = list(range(18))
for i in range(9): topb[9 + i] = 9 + top[i]
gens = [tuple(r0), tuple(top), tuple(r0b), tuple(topb)]
G = sorted(close(gens)); assert len(G) == 6561
A = np.array(G, dtype=np.int64)
idx = {g: i for i, g in enumerate(G)}
n = len(G)

def cycles(p):
    seen = [0] * 18; c = Counter()
    for i in range(18):
        if not seen[i]:
            l = 0; j = i
            while not seen[j]: seen[j] = 1; j = p[j]; l += 1
            c[l] += 1
    return c

cyc = [cycles(g) for g in G]
order = np.array([max(c) for c in cyc])
fixc = np.array([c[1] for c in cyc]); c3 = np.array([c[3] for c in cyc])
def mulp(p, q): return tuple(p[i] for i in q)  # p o q
cubeperm = [mulp(g, mulp(g, g)) for g in G]
adm = np.zeros(n, bool)
for i in range(n):
    if order[i] == 1: adm[i] = True
    elif order[i] == 3: adm[i] = c3[i] in (2, 4, 5, 6)
    else: adm[i] = cycles(cubeperm[i])[1] == 0
print("orders", Counter(order.tolist()), "admissible nonid", adm.sum() - 1); sys.stdout.flush()

# conjugators: all of W x W and swap o (W x W)
sw = tuple(list(range(9, 18)) + list(range(9)))
C = np.array(G + [mulp(sw, g) for g in G], dtype=np.int64)
Cinv = np.argsort(C, axis=1)
# key of a permutation row
B = 18 ** np.arange(18, dtype=object)
def keyrows(M):  # M (k,18) -> python ints via base-18 (fits in int64? 18^18 ~ 3.9e22 no) -> use bytes
    return [r.tobytes() for r in M.astype(np.int8)]
key = {A[i].astype(np.int8).tobytes(): i for i in range(n)}


mul = np.empty((n, n), dtype=np.int16)
for i in range(n):
    R = A[i][A]   # rows: A[i] o A[j]
    mul[i] = [key[r.astype(np.int8).tobytes()] for r in R]
E = key[np.arange(18).astype(np.int8).tobytes()]
inv = np.array([key[np.argsort(A[i]).astype(np.int8).tobytes()] for i in range(n)])
nc = len(C)
conj = np.empty((nc, n), dtype=np.int16)
for ci in range(nc):
    c = C[ci]; cinv = Cinv[ci]
    R = c[A[:, cinv]]
    conj[ci] = [key[r.astype(np.int8).tobytes()] for r in R]
print("tables done"); sys.stdout.flush()
cube = np.array([key[np.array(p).astype(np.int8).tobytes()] for p in cubeperm])
def canon(S):
    M = np.sort(conj[:, S], axis=1)
    return M[np.lexsort(M.T[::-1])[0]].tobytes()
levels = {}
lev = {}
for i in range(n):
    if order[i] == 3 and adm[i]:
        S = sorted({E, i, int(mul[i, i])}); lev.setdefault(canon(S), S)
sz = 3
while lev:
    levels[sz] = list(lev.values())
    print("order", sz, "classes", len(lev)); sys.stdout.flush()
    nxt = {}
    for S in lev.values():
        Sa = np.array(S); inS = np.zeros(n, bool); inS[Sa] = True
        cand = np.nonzero(adm & ~inS & inS[cube])[0]
        done = np.zeros(n, bool)
        for x in cand:
            if done[x]: continue
            if not inS[mul[mul[x, Sa], inv[x]]].all(): continue
            x2 = mul[x, x]
            K = np.unique(np.concatenate([Sa, mul[x, Sa], mul[x2, Sa]]))
            done[K] = True
            if len(K) != 3 * len(S) or not adm[K].all(): continue
            c = canon(K)
            if c not in nxt: nxt[c] = K.tolist()
    lev = nxt; sz *= 3
print("max order", sz // 3)
pickle.dump({'G': G, 'levels': levels}, open('levels.pkl', 'wb'))
