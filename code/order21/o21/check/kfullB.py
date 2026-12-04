# Task 2, implementation B: the FULL K-level system, built with o21's generic unary-CNF builder kgenB.build
# (imported unchanged).  Generic: m x m orbit matrix K, row/column permutations pr, pc induced by t on the
# tau-orbits of lines/points, K[pr i][pc j] = K[i][j] (one unknown per <t>-orbit of cells), known cells given.
# Every cell is modelled, so every row and every column is exact: sums n+1, norms n+7, inner products 7.
# For an f=7 (X, Y, matching) combination this contains the pencils of all fixed points on l (fixed columns,
# known from Y), of all fixed lines through P (fixed rows, from X), and all other rows/columns.
# Bound [hand]: every entry e satisfies e(e-1) <= sum_j K_ij(K_ij - 1) = (n+7) - (n+1) = 6, so e <= 3.
# usage: python kfullB.py run part nparts T   (the 8 combos, done-record kfB_done.txt)
#        python kfullB.py ctrl                (positive / negative controls PG(2,4), PG(2,9), PG(2,16))
import sys, os, time, subprocess, json
HERE = os.path.dirname(os.path.abspath(__file__)); O21 = os.path.join(HERE, '..', 'o21')
sys.path.insert(0, O21); sys.path.insert(0, HERE); os.chdir(O21)
from kpencilB import Enc, write
from kgenB import build
from classes7 import load, NB, F, cp
from combo7 import combine
from xy_lrat import cad, CHK1, CHK2
EIGHT = [(43, 43, (0, 1)), (43, 43, (1, 0))] + [(48, 48, p) for p in
         [(0, 1, 2), (0, 2, 1), (1, 0, 2), (1, 2, 0), (2, 0, 1), (2, 1, 0)]]
def model(n, pr, pc, known, ub=3):
    """known: dict (i, j) -> int.  Returns (Enc, cells, var dict orbit-rep -> unary list)."""
    m = len(pr); E = Enc(); rep = {}; var = {}
    for i in range(m):
        for j in range(m):
            if (i, j) in rep: continue
            orb = []; a, b = i, j
            while (a, b) not in orb: orb.append((a, b)); a, b = pr[a], pc[b]
            for c in orb: rep[c] = (i, j)
            kv = {known[c] for c in orb if c in known}
            assert len(kv) <= 1, ('inconsistent known values on a t-orbit', orb, kv)
            var[(i, j)] = kv.pop() if kv else E.entry(('K', i, j), ub)
    cells = [[var[rep[(i, j)]] for j in range(m)] for i in range(m)]
    build(E, cells, n=n); return E, cells, var
def solve(E, tag, T, check=True):
    fn = os.path.join(HERE, 'tmp', f'kfB_{tag}.cnf'); write(E, fn)
    st, dt = cad(fn, T); extra = f' vars={E.pool.top} clauses={len(E.cls)}'
    if st == 'UNSAT' and check:
        sz = os.path.getsize(fn + '.lrat')
        r1 = subprocess.run([CHK1, fn, fn + '.lrat'], capture_output=True, text=True).stdout.strip()
        r2 = subprocess.run([CHK2, fn, fn + '.lrat'], capture_output=True, text=True).stdout.strip()
        ok1 = 'VERIFIED' in r1 and 'NOT' not in r1; ok2 = r2.startswith('VERIFIED')
        extra += f' lrat={sz} chk1={"OK" if ok1 else r1.replace(" ", "_")} chk2={"OK" if ok2 else r2.replace(" ", "_")}'
    for f in (fn, fn + '.lrat'):
        if os.path.exists(f): os.remove(f)
    return st, dt, extra
def combo_known(K):
    return {(i, j): K[i][j] for i in range(len(K)) for j in range(len(K)) if K[i][j] >= 0}
def ctrl_cases():
    """(name, n, pr, pc, known, expected).  Known parts mimic the f=7 use: the fixed rows and fixed columns."""
    out = []
    for q in (4, 9, 16):
        d = json.load(open(os.path.join(O21, f'pg{q}.json'))); K = d['K']; m = d['m']; pi = d['pi']; fx = d['fixed']
        kn = {(i, j): K[i][j] for i in range(m) for j in range(m) if i in fx or j in fx}
        out.append((f'PG(2,{q}) fixed rows+cols known', q, pi, pi, kn, 'SAT'))
        out.append((f'PG(2,{q}) all free', q, pi, pi, {}, 'SAT'))
        out.append((f'PG(2,{q}) fixed rows+cols + half of the other cells known', q, pi, pi,
                    {**kn, **{(i, j): K[i][j] for i in range(m) for j in range(m) if (i * 7 + j * 3) % 2 == 0}}, 'SAT'))
        out.append((f'PG(2,{q}) all known (true K)', q, pi, pi, {(i, j): K[i][j] for i in range(m) for j in range(m)}, 'SAT'))
        if m > 3:   # negative: fixed row, a cycle of 2s and a cycle of 0s replaced by 1s (sum kept, norm broken)
            fr = fx[0]; row = K[fr]
            j1 = next(j for j in range(m) if j not in fx and row[j] >= 1)
            j2 = next(j for j in range(m) if j not in fx and j not in (j1, pi[j1], pi[pi[j1]]) and row[j] >= row[j1])
            bad = dict(kn)
            for j in (j1, pi[j1], pi[pi[j1]]): bad[(fr, j)] = row[j1] - 1
            for j in (j2, pi[j2], pi[pi[j2]]): bad[(fr, j)] = row[j2] + 1
            out.append((f'PG(2,{q}) negative: fixed row {fr}, cycle {j1} -1, cycle {j2} +1 (sum kept, norm broken)', q, pi, pi, bad, 'UNSAT'))
    return out
if __name__ == '__main__':
    if sys.argv[1] == 'run':
        C = load(); part, nparts, T = int(sys.argv[2]), int(sys.argv[3]), float(sys.argv[4])
        donef = os.path.join(HERE, 'kfB_done.txt')
        done = {l.split('|')[0].strip() for l in open(donef)} if os.path.exists(donef) else set()
        for idx, (x, y, p) in enumerate(EIGHT):
            if idx % nparts != part: continue
            key = f'{x} {y} {"".join(map(str, p))}'
            if key in done: continue
            E, _, _ = model(18, cp, cp, combo_known(combine(C[x], C[y], p)))
            st, dt, extra = solve(E, idx, T)
            line = f'{key} | {st} {dt:.1f}{extra}'; open(donef, 'a').write(line + '\n'); print(line, flush=True)
    elif sys.argv[1] == 'ctrl':
        for name, n, pr, pc, kn, exp in ctrl_cases():
            E, _, _ = model(n, pr, pc, kn)
            st, dt, extra = solve(E, 'ctrl', float(sys.argv[2]) if len(sys.argv) > 2 else 600, check=False)
            print(f'{name}: {st} (expected {exp}) {dt:.1f}s{extra}', 'OK' if st == exp else 'MISMATCH', flush=True)
