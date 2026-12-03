# Positive control for the symmetric lift model: PG(2,q), q = 2^k, antiflag sigma of order q+1 (v -> mu v),
# t = phi^r (phi = Frobenius (a,v) -> (a^2,v^2)), t sigma t^-1 = sigma^(2^r).
# Base points: m_0 = a t-fixed line through P, x_0 = m_0 cap l, point reps on m_0, line reps through x_0.
# Checks: (i) base equations (partitions, differences), (ii) S_{pi'(i),pi(j)} = mult * S_ij.
# Writes JSON {p, mult, K, rowperm, colperm, S} to pgt_<q>_<r>.json.   usage: pgt.py k r
import sys, json
k = int(sys.argv[1]); r = int(sys.argv[2]); q = 2 ** k; Q = q * q; e = 2 * k
POLY = {4: 0b10011, 6: 0b1000011, 8: 0b100011101}[e]
def mul(a, b):
    res = 0
    while b:
        if b & 1: res ^= a
        b >>= 1; a <<= 1
        if a & Q: a ^= POLY
    return res
def pw(a, n):
    res = 1
    for _ in range(n): res = mul(res, a)
    return res
Fq = sorted({pw(2, (q + 1) * t) for t in range(q - 1)} | {0})
mu = pw(2, q - 1)
tr = lambda v: v ^ pw(v, q)
inv = {x: next(y for y in Fq if y and mul(x, y) == 1) for x in Fq if x}
def norm(a, v):
    if a: return (1, mul(inv[a], v))
    return (0, min(mul(c, v) for c in Fq if c))
P_ = sorted({norm(a, v) for a in Fq for v in range(Q) if a or v})
idx = {pt: i for i, pt in enumerate(P_)}; N = len(P_)
inc = lambda pt, l: (mul(pt[0], l[0]) ^ tr(mul(pt[1], l[1]))) == 0
lines = [frozenset(i for i, pt in enumerate(P_) if inc(pt, l)) for l in P_]
lidx = {s: i for i, s in enumerate(lines)}
sig = [idx[norm(a, mul(mu, v))] for a, v in P_]
def frob(a, v, t):
    for _ in range(t): a, v = mul(a, a), mul(v, v)
    return a, v
tt = [idx[norm(*frob(a, v, r))] for a, v in P_]
lmap = lambda perm: [lidx[frozenset(perm[x] for x in s)] for s in lines]
sigL, tL = lmap(sig), lmap(tt)
comp = lambda f, g: [f[g[x]] for x in range(len(g))]
def pwp(f, n):
    res = list(range(len(f)))
    for _ in range(n): res = comp(f, res)
    return res
p = q + 1; n = q; m = n - 1
mult = pow(2, r, p)
# t sigma t^-1 = sigma^mult  (on points)
tinv = [0] * N
for x in range(N): tinv[tt[x]] = x
assert comp(tt, comp(sig, tinv)) == pwp(sig, mult), "normalising relation"
P0 = next(x for x in range(N) if sig[x] == x)
l0 = next(L for L in range(N) if sigL[L] == L)
assert P0 not in lines[l0]
pencil = [L for L in range(N) if P0 in lines[L]]
m0 = next(L for L in pencil if tL[L] == L and L != l0)
x0 = next(iter(lines[m0] & lines[l0])); assert tt[x0] == x0
def orbit(f, x):
    o = [x]; y = f[x]
    while y != x: o.append(y); y = f[y]
    return o
Os, seen = [], set(lines[l0]) | {P0}
for x in sorted(lines[m0]):
    if x not in seen: o = orbit(sig, x); seen |= set(o); Os.append(x)   # base point on m0
Ls, seenL = [], set(pencil) | {l0}
for L in range(N):
    if x0 in lines[L] and L not in seenL: o = orbit(sigL, L); seenL |= set(o); Ls.append(L)
assert len(Os) == m and len(Ls) == m
# coordinates: point (j,g) = sig^g(Os[j]); line (i,h) = sigL^h(Ls[i])
coord = {}
for j, b in enumerate(Os):
    y = b
    for g in range(p): coord[y] = (j, g); y = sig[y]
lcoord = {}
for i, b in enumerate(Ls):
    y = b
    for h in range(p): lcoord[y] = (i, h); y = sigL[y]
S = [[sorted(coord[x][1] for x in lines[Ls[i]] if x in coord and coord[x][0] == j) for j in range(m)] for i in range(m)]
K = [[len(s) for s in row] for row in S]
colperm = [coord[tt[b]][0] for b in Os]; rowperm = [lcoord[tL[b]][0] for b in Ls]
assert all(coord[tt[b]][1] == 0 for b in Os) and all(lcoord[tL[b]][1] == 0 for b in Ls)
ok = all(sorted(mult * x % p for x in S[i][j]) == S[rowperm[i]][colperm[j]] for i in range(m) for j in range(m))
units = [x for x in range(1, p)]
base = all(0 not in S[i][j] for i in range(m) for j in range(m))
for i in range(m):
    base &= sorted(x for s in S[i] for x in s) == units
for j in range(m):
    base &= sorted(x for i in range(m) for x in S[i][j]) == units
for i in range(m):
    for i2 in range(i, m):
        for d in range(1, p):
            base &= sum(1 for j in range(m) for x in S[i][j] if (x - d) % p in S[i2][j]) == 1
for j in range(m):
    for j2 in range(j, m):
        for d in range(1, p):
            base &= sum(1 for i in range(m) for x in S[i][j] if (x - d) % p in S[i][j2]) == 1
nfix = sum(1 for j in range(m) if colperm[j] == j), sum(1 for i in range(m) if rowperm[i] == i)
print(f'q={q} t=phi^{r} mult={mult} base eqs {base} symmetry {ok} fixed cols/rows {nfix} rowperm {rowperm} colperm {colperm}')
json.dump(dict(p=p, mult=mult, K=K, rowperm=rowperm, colperm=colperm, S=S), open(f'pgt_{q}_{r}.json', 'w'))
