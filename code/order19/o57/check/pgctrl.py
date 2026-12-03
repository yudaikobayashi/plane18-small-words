# Positive controls (o57check): PG(2,q), q even, V = GF(q^2) + GF(q).  sigma = mult by w (order q+1) on GF(q^2),
# fixes P=<(0,1)> and l = GF(q^2)+0.  t = (a,b) -> (a^(2^e), b^(2^e)),  t sigma = sigma^k t with k = 2^e mod (q+1).
# Compute normalised S_ij, check S_{pi' i, pi j} = k S_ij, check the true S satisfies my fixsub encoding
# (by assumptions), and solve the fixed-row sub-problem freely (expect SAT).
import sys, itertools
from pysat.solvers import Solver
from fixsub import build

def gf(deg, poly):
    def mul(x, y):
        r = 0
        while y:
            if y & 1: r ^= x
            y >>= 1; x <<= 1
            if x >> deg: x ^= poly
        return r
    return mul

def run(q, e, poly2):
    d2 = {4: 4, 16: 8}[q]                # GF(q^2) degree over GF(2)
    mul = gf(d2, poly2); Q = q * q
    def pw(x, n):
        r = 1
        for _ in range(n): r = mul(r, x)
        return r
    sub = [x for x in range(Q) if pw(x, q) == x]; assert len(sub) == q
    subs = [x for x in sub if x]
    p = q + 1
    w = next(x for x in range(2, Q) if pw(x, p) == 1)
    assert all(pw(w, m) != 1 for m in range(1, p))
    def norm(v):
        a, b = v
        return min((mul(l, a), mul(l, b)) for l in subs)
    pts = sorted({norm((a, b)) for a in range(Q) for b in sub if (a, b) != (0, 0)})
    assert len(pts) == q * q + q + 1
    pid = {v: n for n, v in enumerate(pts)}
    # lines: span of two points
    lines = set()
    for x in range(len(pts)):
        for y in range(x + 1, len(pts)):
            a1, b1 = pts[x]; a2, b2 = pts[y]
            L = frozenset(pid[norm((mul(l1, a1) ^ mul(l2, a2), mul(l1, b1) ^ mul(l2, b2)))]
                          for l1 in sub for l2 in sub if (l1, l2) != (0, 0))
            lines.add(L)
    lines = sorted(lines, key=sorted); assert len(lines) == len(pts) and all(len(L) == q + 1 for L in lines)
    lid = {L: n for n, L in enumerate(lines)}
    sig = [pid[norm((mul(w, a), b))] for a, b in pts]
    fe = 1 << e
    tt = [pid[norm((pw(a, fe), pw(b, fe)))] for a, b in pts]
    k = pow(2, e, p)
    def sigl(L): return lid[frozenset(sig[x] for x in L)]
    def tl(L): return lid[frozenset(tt[x] for x in L)]
    sigk = lambda x, n: x if n == 0 else sigk(sig[x], n - 1)
    for x in range(len(pts)): assert tt[sig[x]] == sigk(tt[x], k)
    P = pid[norm((0, 1))]
    l = next(n for n, L in enumerate(lines) if P not in L and all(sig[x] in L for x in L))
    pencil = [n for n, L in enumerate(lines) if P in lines[n]]
    # m0 = t-fixed line through P
    fixedpen = [n for n in pencil if tl(lines[n]) == n]; assert len(fixedpen) == 1
    m = [fixedpen[0]]
    for g in range(1, p): m.append(sigl(lines[m[-1]]))
    X = next(x for x in lines[m[0]] if x in lines[l])
    xs = [next(y for y in lines[m[g]] if y in lines[l]) for g in range(p)]
    # point orbits: reps O_j ∩ m0
    preps = [x for x in lines[m[0]] if x != P and x != X]
    def orbit_pt(x):
        o = [x]
        for _ in range(p - 1): o.append(sig[o[-1]])
        return o
    plab = {}
    for j, x in enumerate(preps):
        for g, y in enumerate(orbit_pt(x)): plab[y] = (j, g)
    assert len(plab) == (q - 1) * p
    lreps = [n for n, L in enumerate(lines) if X in L and n != l and P not in L]
    llab = {}
    for i, n in enumerate(lreps):
        cur = n
        for h in range(p): llab[cur] = (i, h); cur = sigl(lines[cur])
    nn = q - 1
    S = [[set() for _ in range(nn)] for _ in range(nn)]
    for i, n in enumerate(lreps):
        for x in lines[n]:
            if x in plab:
                j, g = plab[x]; S[i][j].add(g)
    pi = [plab[tt[preps[j]]][0] for j in range(nn)]
    for j in range(nn): assert plab[tt[preps[j]]][1] == 0
    pip = [llab[tl(lines[lreps[i]])][0] for i in range(nn)]
    for i in range(nn): assert llab[tl(lines[lreps[i]])][1] == 0
    for i in range(nn):
        for j in range(nn): assert S[pip[i]][pi[j]] == {k * g % p for g in S[i][j]}
    for i in range(nn):     # row partition
        assert sorted(g for j in range(nn) for g in S[i][j]) == list(range(1, p))
    frows = [i for i in range(nn) if pip[i] == i]
    # column orbits under pi
    seen = set(); corb = []
    for j in range(nn):
        if j in seen: continue
        o = [j]
        while pi[o[-1]] != j: o.append(pi[o[-1]])
        seen |= set(o); corb.append(o)
    Kval = [[len(S[i][o[0]]) for o in corb] for i in frows]
    cl, pool, mem, cols = build(p, k, len(frows), [len(o) for o in corb], Kval)
    # true assignment as assumptions
    assum = []
    for r, i in enumerate(frows):
        for oi, o in enumerate(corb):
            for g in range(1, p):
                v = mem(r, (oi, 0), g)
                assum.append(v if g in S[i][o[0]] else -v)
    assum = list({abs(a): a for a in assum}.values())
    with Solver(name='cadical195', bootstrap_with=cl) as s:
        ok_true = s.solve(assumptions=assum)
        free = s.solve()
    print(f'PG(2,{q}) e={e} k={k} ord(t)={len(set(itertools.accumulate([k]*20, lambda a,_: a*k%p)))} fixed rows={len(frows)} '
          f'col orbits={[len(o) for o in corb]} true-S satisfies={ok_true} free={("SAT" if free else "UNSAT")} vars={pool.top} clauses={len(cl)}', flush=True)

if __name__ == '__main__':
    cases = [(4, 1), (4, 2), (16, 1), (16, 2), (16, 4)]
    if len(sys.argv) > 2: cases = [(int(sys.argv[1]), int(sys.argv[2]))]
    for q, e in cases:
        poly = {4: 0b10011, 16: 0b100011101}[q]
        run(q, e, poly)
