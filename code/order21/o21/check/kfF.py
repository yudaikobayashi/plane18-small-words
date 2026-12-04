# Drivers for implementation F (kfullF.py).
#   python kfF.py combo-check          : my own (X, Y, matching) -> K construction vs o21/combo7.combine on all 926
#   python kfF.py xy part nparts T     : task 1b(ii) second encoding of the SAME relaxation as o21/kxyB.py
#                                        (modelled cells = pencil row cycles of P and dual-pencil column cycles of l,
#                                        same bounds), done-record xyF_done_<part>.txt
#   python kfF.py full part nparts T   : task 2, full K-level system for the 8 remaining combinations (kfF_done.txt)
#   python kfF.py ctrl                 : positive / negative controls on PG(2,4), PG(2,9), PG(2,16)
import sys, os, glob, json, itertools
HERE = os.path.dirname(os.path.abspath(__file__)); O21 = os.path.join(HERE, '..', 'o21')
sys.path.insert(0, HERE)
from kfullF import Model, solve
F = 7; NB = 14; M = F + 3 * NB
CP = list(range(F)) + [F + 3 * b + (r + 1) % 3 for b in range(NB) for r in range(3)]
S16 = [5, 31, 35, 43, 47, 48, 50, 51, 53, 55, 57, 58, 66, 68, 69, 73]
EIGHT = [(43, 43, (0, 1)), (43, 43, (1, 0))] + [(48, 48, p) for p in
         [(0, 1, 2), (0, 2, 1), (1, 0, 2), (1, 2, 0), (2, 0, 1), (2, 1, 0)]]
def load_classes():
    sys.path.insert(0, O21); cwd = os.getcwd(); os.chdir(O21)
    from classes7 import load
    C = load(); os.chdir(cwd); return C
def isB(row): return 3 in row[1:F]
def nB(X): return sum(1 for r in range(1, F) if isB(X[r]))
def mycombine(X, Y, perm):
    """K (M x M, -1 = unknown): fixed rows = X; fixed column c = Y row ycol(c) read as a column.
    X's B columns (columns holding a 3 in rows 1..6, increasing) are matched to Y's B rows (increasing) by perm."""
    K = [[-1] * M for _ in range(M)]
    for r in range(F): K[r] = list(X[r])
    XBc = sorted(c for c in range(1, F) if any(X[r][c] == 3 for r in range(1, F)))
    XAc = [c for c in range(1, F) if c not in XBc]
    YB = [r for r in range(1, F) if isB(Y[r])]; YA = [r for r in range(1, F) if not isB(Y[r])]
    assert len(XBc) == len(YB)
    ycol = {0: 0}
    for k, c in enumerate(XBc): ycol[c] = YB[perm[k]]
    for c, r in zip(XAc, YA): ycol[c] = r
    for c in range(F):
        y = Y[ycol[c]]
        assert (y[0] == 1) and ((3 in y[1:F]) == (c in XBc))
        for i in range(F, M): K[i][c] = y[i]
    return K
def xy_jobs(C):
    return [(x, y, p) for x in S16 for y in S16 if nB(C[x]) == nB(C[y]) for p in itertools.permutations(range(nB(C[x])))]
def xy_model(K):
    """Same relaxation as kxyB.model: modelled = triples (r, b) with r a pencil row cycle (K[F+3r][0] > 0) or
    b a dual-pencil column cycle (K[0][F+3b] > 0); bound 4, or min(4, (7 - s_b) // c_r) on pencil rows."""
    pen = {r for r in range(NB) if K[F + 3 * r][0] > 0}; dpen = {b for b in range(NB) if K[0][F + 3 * b] > 0}
    known = {(i, j): K[i][j] for i in range(M) for j in range(M) if K[i][j] >= 0}
    def modelled(i, j):
        r, b = (i - F) // 3, (j - F) // 3
        return r in pen or b in dpen
    def ub(i, j):
        r, b = (i - F) // 3, (j - F) // 3
        cr = K[F + 3 * r][0]; sb = sum(K[t][F + 3 * b] for t in range(F))
        return 4 if cr == 0 else min(4, (7 - sb) // cr)
    return Model(18, CP, CP, known, ub=ub, modelled=modelled)
def full_model(K, ub=3):
    known = {(i, j): K[i][j] for i in range(M) for j in range(M) if K[i][j] >= 0}
    return Model(18, CP, CP, known, ub=ub)
if __name__ == '__main__':
    mode = sys.argv[1]
    if mode == 'combo-check':
        C = load_classes(); sys.path.insert(0, O21); os.chdir(O21)
        from combo7 import combine
        J = xy_jobs(C); bad = sum(1 for x, y, p in J if mycombine(C[x], C[y], p) != combine(C[x], C[y], p))
        print(f'jobs {len(J)}  differing constructions {bad}')
    elif mode in ('xy', 'full'):
        C = load_classes(); part, nparts, T = int(sys.argv[2]), int(sys.argv[3]), float(sys.argv[4])
        J = xy_jobs(C) if mode == 'xy' else EIGHT
        pre = 'xyF_done_' if mode == 'xy' else 'kfF_done_'
        done = {l.split('|')[0].strip() for f in glob.glob(os.path.join(HERE, pre + '*.txt')) for l in open(f)}
        donef = os.path.join(HERE, f'{pre}{part}.txt')
        for idx, (x, y, p) in enumerate(J):
            if idx % nparts != part: continue
            key = f'{x} {y} {"".join(map(str, p))}'
            if key in done: continue
            K = mycombine(C[x], C[y], p)
            mdl = xy_model(K) if mode == 'xy' else full_model(K)
            st, dt, extra = solve(mdl, f'{mode}{idx}', T, check=(mode == 'full'))
            line = f'{key} | {st} {dt:.1f}{extra}'; open(donef, 'a').write(line + '\n'); print(line, flush=True)
    elif mode == 'ctrl':
        for q in (4, 9, 16):
            d = json.load(open(os.path.join(O21, f'pg{q}.json'))); K = d['K']; m = d['m']; pi = d['pi']; fx = d['fixed']
            kn = {(i, j): K[i][j] for i in range(m) for j in range(m) if i in fx or j in fx}
            cases = [('fixed rows+cols known', kn, 'SAT'), ('all free', {}, 'SAT'),
                     ('true K forced', {(i, j): K[i][j] for i in range(m) for j in range(m)}, 'SAT'),
                     ('fixed rows+cols + half of the other cells known', {**kn, **{(i, j): K[i][j] for i in range(m)
                      for j in range(m) if (i * 7 + j * 3) % 2 == 0}}, 'SAT')]
            if m > 3:
                fr = fx[0]; row = K[fr]
                j1 = next(j for j in range(m) if j not in fx and row[j] >= 1)
                j2 = next(j for j in range(m) if j not in fx and j not in (j1, pi[j1], pi[pi[j1]]) and row[j] >= row[j1])
                bad = dict(kn)
                for j in (j1, pi[j1], pi[pi[j1]]): bad[(fr, j)] = row[j1] - 1
                for j in (j2, pi[j2], pi[pi[j2]]): bad[(fr, j)] = row[j2] + 1
                cases.append((f'negative (fixed row {fr}: cycle {j1} -1, cycle {j2} +1 (sum kept, norm broken))', bad, 'UNSAT'))
            for name, known, exp in cases:
                st, dt, extra = solve(Model(q, pi, pi, known), f'ctrl{q}', float(sys.argv[2]) if len(sys.argv) > 2 else 900, check=False)
                print(f'PG(2,{q}) {name}: {st} (expected {exp}) {dt:.1f}s{extra}', 'OK' if st == exp else 'MISMATCH', flush=True)
