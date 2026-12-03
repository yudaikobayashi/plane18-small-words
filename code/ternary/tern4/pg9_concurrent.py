# Check: in PG(2,9) the analogue of the (18,12) survivor exists, i.e. a word of C3^perp
# with +1 on n/3 points of each of three concurrent lines and -1 on 2n/3 points of a fourth
# line through the same point (weight 5n/3 = 15).  Space of words supported on 4 concurrent
# lines minus the centre, orthogonal (mod 3) to all lines; enumerate it.
import itertools
p = 3
# GF(9) = F3[i]/(i^2+1)
E = [(a, b) for a in range(3) for b in range(3)]
def add(x, y): return ((x[0] + y[0]) % 3, (x[1] + y[1]) % 3)
def mul(x, y): return ((x[0] * y[0] - x[1] * y[1]) % 3, (x[0] * y[1] + x[1] * y[0]) % 3)
Z, O = (0, 0), (1, 0)
inv = {x: y for x in E for y in E if mul(x, y) == O}
def norm(v):
    for c in v:
        if c != Z:
            iv = inv[c]; return tuple(mul(iv, t) for t in v)
pts = sorted({norm(v) for v in itertools.product(E, repeat=3) if v != (Z, Z, Z)})
idx = {q: i for i, q in enumerate(pts)}
def dot(u, v):
    s = Z
    for x, y in zip(u, v): s = add(s, mul(x, y))
    return s
lines = [[idx[q] for q in pts if dot(L, q) == Z] for L in pts]
N = len(pts); print('points', N)
X = idx[norm((Z, Z, O))]
through = [L for L in lines if X in L][:4]
supp = sorted({q for L in through for q in L if q != X})
col = {q: i for i, q in enumerate(supp)}
# linear system over F3: for each line, sum of w on its support points = 0
rows = []
for L in lines:
    r = [0] * len(supp)
    for q in L:
        if q in col: r[col[q]] = 1
    rows.append(r)
# nullspace mod 3
def nullspace(rows, n):
    M = [r[:] for r in rows]; piv = []; rr = 0
    for c in range(n):
        pr = next((i for i in range(rr, len(M)) if M[i][c] % 3), None)
        if pr is None: continue
        M[rr], M[pr] = M[pr], M[rr]
        iv = 1 if M[rr][c] % 3 == 1 else 2
        M[rr] = [(x * iv) % 3 for x in M[rr]]
        for i in range(len(M)):
            if i != rr and M[i][c] % 3:
                f = M[i][c]; M[i] = [(x - f * y) % 3 for x, y in zip(M[i], M[rr])]
        piv.append(c); rr += 1
    free = [c for c in range(n) if c not in piv]
    basis = []
    for f in free:
        v = [0] * n; v[f] = 1
        for i, c in enumerate(piv): v[c] = (-M[i][f]) % 3
        basis.append(v)
    return basis
B = nullspace(rows, len(supp)); print('dim', len(B))
best = {}
for coef in itertools.product(range(3), repeat=len(B)):
    if not any(coef): continue
    w = [sum(c * b[i] for c, b in zip(coef, B)) % 3 for i in range(len(supp))]
    wt = sum(1 for x in w if x)
    pat = tuple(sorted((sum(1 for q in L if q != X and w[col[q]] == 1), sum(1 for q in L if q != X and w[col[q]] == 2)) for L in through))
    best.setdefault(wt, set()).add(pat)
for wt in sorted(best)[:3]: print('weight', wt, 'line patterns (+,-) on the 4 lines:', sorted(best[wt]))
