# f=7, K-level (X, Y, matching) test, implementation A (CP-SAT), written independently of kxyB.py/kgenB.py.
# Known: K on fixed rows (X) and fixed columns (Y).  Unknown: (p,q,r) for (pencil row cycle, any block) and
# (any row cycle, dual-pencil block).  Constraints:
#  rows: fixed rows and pencil-cycle rows are complete -> sum 19, norm 25, products 7 among them (exact);
#        other cycle rows: partial sums over known+modelled cells <= 19/25, products with complete rows <= 7
#        unless the other row is i0 (row i0 is zero outside fixed columns and dual-pencil blocks) -> exact.
#  columns: fixed columns and dual-pencil block columns complete -> exact among them; column j0 exact with all;
#        other block columns: partial <= .
import sys, os, itertools, glob
from ortools.sat.python import cp_model
from classes7 import load, NB, F, cp
from combo7 import combine, nB
M = len(cp)
def check(K, T=600):
    m = cp_model.CpModel()
    pen = [b for b in range(NB) if K[F + 3 * b][0] > 0]; dpen = [b for b in range(NB) if K[0][F + 3 * b] > 0]
    V = {}
    def var(r, b):
        if (r, b) not in V: V[(r, b)] = [m.NewIntVar(0, 7, f'v{r}_{b}_{k}') for k in range(3)]
        return V[(r, b)]
    def cell(i, j):
        if i < F or j < F: return K[i][j]
        r, rot = (i - F) // 3, (i - F) % 3; b, k = (j - F) // 3, (j - F) % 3
        if r in pen or b in dpen: return var(r, b)[(k - rot) % 3]
        return None
    G = [[cell(i, j) for j in range(M)] for i in range(M)]
    full_r = set(range(F)) | {F + 3 * r + t for r in pen for t in range(3)}
    full_c = set(range(F)) | {F + 3 * b + t for b in dpen for t in range(3)}
    cache = {}
    def mul(x, y):
        if isinstance(x, int) or isinstance(y, int): return x * y
        key = (min(x.Index(), y.Index()), max(x.Index(), y.Index()))
        if key not in cache:
            z = m.NewIntVar(0, 49, ''); m.AddMultiplicationEquality(z, [x, y]); cache[key] = z
        return cache[key]
    def known(x): return x is not None
    def lines(vecs, full, special):
        n = len(vecs)
        for i in range(n):
            s = [x for x in vecs[i] if known(x)]
            if not s: continue
            m.Add(sum(s) == 19) if i in full else m.Add(sum(s) <= 19)
            for k in range(i, n):
                both = [(a, b) for a, b in zip(vecs[i], vecs[k]) if known(a) and known(b)]
                if not both: continue
                e = sum(mul(a, b) for a, b in both); t = 25 if i == k else 7
                exact = (i in full and k in full) or (i == special and k in full) or (i == special) and all(
                    known(b) or (isinstance(a, int) and a == 0) for a, b in zip(vecs[i], vecs[k]))
                m.Add(e == t) if exact else m.Add(e <= t)
    lines(G, full_r, 0)
    lines([[G[i][j] for i in range(M)] for j in range(M)], full_c, 0)
    sv = cp_model.CpSolver(); sv.parameters.max_time_in_seconds = T; sv.parameters.num_workers = 1
    return sv.StatusName(sv.Solve(m))
if __name__ == '__main__':
    C = load(); S = [5, 31, 35, 43, 47, 48, 50, 51, 53, 55, 57, 58, 66, 68, 69, 73]
    jobs = [(x, y, p) for x in S for y in S if nB(C[x]) == nB(C[y]) for p in itertools.permutations(range(nB(C[x])))]
    part, nparts, T = int(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3])
    done = {l.split('|')[0].strip() for f in glob.glob('kXYA_done_*.txt') for l in open(f)}
    for idx, (x, y, p) in enumerate(jobs):
        if idx % nparts != part: continue
        key = f'{x} {y} {"".join(map(str, p))}'
        if key in done: continue
        st = check(combine(C[x], C[y], p), T)
        open(f'kXYA_done_{part}.txt', 'a').write(f'{key} | {st}\n'); print(key, st, flush=True)
