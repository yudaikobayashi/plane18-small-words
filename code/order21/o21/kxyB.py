# f=7, K-level test for a pair (X = fixed-row class, Y = fixed-column class (transposed), matching of the B rows),
# implementation B (unary CNF via kgenB).  Both X and Y must be among the 16 K-feasible classes (the K-level
# pencil test applies to the fixed rows / pencil of P and, dually, to the fixed columns / dual pencil of l).
# Known: 7 fixed rows (X), 7 fixed columns (Y, over all 14 row cycles).  Modelled unknowns: triples of the
# 3 pencil row cycles (c > 0 on j0) on all blocks, and of all row cycles on the 3 column cycles with a0 > 0.
import sys, os, itertools, time
from kpencilB import Enc, write, solve_check
from kgenB import build
from classes7 import load, NB, F, cp
from combo7 import combine, nB
from solve7 import run
M = len(cp)
def model(K):
    E = Enc(); trip = {}
    pen = [b for b in range(NB) if K[F + 3 * b][0] > 0]          # pencil row cycles
    dpen = [b for b in range(NB) if K[0][F + 3 * b] > 0]         # dual pencil column cycles
    def T(r, b):
        if (r, b) not in trip:
            sb = sum(K[i][F + 3 * b] for i in range(7)); cr = K[F + 3 * r][0]
            ub = 4 if cr == 0 else min(4, (7 - sb) // cr)
            trip[(r, b)] = [E.entry(('t', r, b, k), ub) for k in range(3)]
        return trip[(r, b)]
    cells = [list(K[i]) for i in range(7)]
    for r in range(NB):
        for rot in range(3):
            row = [K[F + 3 * r + rot][j] for j in range(F)]
            for b in range(NB):
                if r in pen or b in dpen: row += [T(r, b)[(k - rot) % 3] for k in range(3)]
                else: row += [None] * 3
            cells.append(row)
    build(E, cells); return E
if __name__ == '__main__':
    os.makedirs('kXY', exist_ok=True)
    C = load(); S = [5, 31, 35, 43, 47, 48, 50, 51, 53, 55, 57, 58, 66, 68, 69, 73]
    jobs = []
    for x in S:
        for y in S:
            if nB(C[x]) != nB(C[y]): continue
            for perm in itertools.permutations(range(nB(C[x]))): jobs.append((x, y, perm))
    part, nparts, T = int(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3])
    donef = f'kXY_done_{part}.txt'
    import glob
    done = {l.split('|')[0].strip() for f in glob.glob('kXY_done_*.txt') for l in open(f)}
    for idx, (x, y, perm) in enumerate(jobs):
        if idx % nparts != part: continue
        key = f'{x} {y} {"".join(map(str, perm))}'
        if key in done: continue
        t0 = time.time(); E = model(combine(C[x], C[y], perm)); fn = f'kXY/j{idx}.cnf'; write(E, fn)
        st, _, dt = run(fn, T)
        os.remove(fn)
        line = f'{key} | {st} {dt:.1f}'
        open(donef, 'a').write(line + '\n'); print(line, flush=True)
