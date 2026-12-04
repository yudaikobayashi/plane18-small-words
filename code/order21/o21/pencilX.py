# f=7 flag, implementation A, "pencil" subproblem depending only on the fixed-row class X:
# rows = 7 fixed lines (K from class X) + the 3 line-orbit 3-cycles through the tau-orbit of P
# (cycle 0: K=2 on column j0, cycles 1,2: K=1 on j0 -- column j0 type (2,1,1), o21.md H3), all their other cells free.
# Exact: all row pairs among these 16 rows over all 49 columns; column pairs (j0, j) exact (pencil of P covers
# every point once); other column pairs <= 1; row sums 19.
# usage: pencilX.py T first last [tag]   (resumable: <tag>_done.txt)
import sys, os, subprocess
from lift7 import build3, write
from classes7 import load, cp, NB, F
from solve7 import run
M = len(cp)
CHK1 = r'..\ord5\lratcheck.exe'; CHK2 = r'..\o5stage\lrat2.exe'
CYC = [0, 1, 2]   # the cycles through P use row-cycle slots 0,1,2 (rows 7..15)
def model_for(Xr):
    K = [[None] * M for _ in range(M)]
    for r in range(7): K[r] = list(Xr[r])
    for b in CYC:
        for k in range(3):
            i = F + 3 * b + k
            K[i] = [None] * M; K[i][0] = 2 if b == 0 else 1
    R = list(range(7)) + [F + 3 * b + k for b in CYC for k in range(3)]
    u = []
    for b in range(NB):
        j = F + 3 * b; r = next((r for r in range(7) if Xr[r][j] > 0), None)
        if r is not None: u.append((r, j, 0, True))
    for b in CYC: u.append((F + 3 * b, 0, 0, True))     # row-cycle gauge: 0 in S_{rep, j0}
    u.append((0, F, 1, True))                            # multiplier: S_{i0, col 7} = {0,1}
    return K, R, u
if __name__ == '__main__':
    T = float(sys.argv[1]); first, last = int(sys.argv[2]), int(sys.argv[3]); tag = sys.argv[4] if len(sys.argv) > 4 else 'pX'
    lrat = 'lrat' in sys.argv
    C = load(); donef = f'{tag}_done.txt'; os.makedirs(tag, exist_ok=True)
    for c in range(first, min(last, len(C))):
        done = {int(l.split()[0]) for l in open(donef)} if os.path.exists(donef) else set()
        if c in done: continue
        K, R, u = model_for(C[c])
        out, pool = build3(7, 2, K, cp, cp, R, fullcols=[0], rowsum=19, units=u)
        fn = f'{tag}/c{c}.cnf'; write(out, pool, fn)
        st, model, dt = run(fn, T, lrat=lrat)
        res = [str(c), st, f'{dt:.1f}', f'vars={pool.top}', f'clauses={len(out)}']
        if st == 'UNSAT' and lrat:
            sz = os.path.getsize(fn + '.lrat')
            r1 = subprocess.run([CHK1, fn, fn + '.lrat'], capture_output=True, text=True).stdout.strip()
            r2 = subprocess.run([CHK2, fn, fn + '.lrat'], capture_output=True, text=True).stdout.strip()
            res += [f'lrat_bytes={sz}', 'chk1=' + r1.replace(' ', '_'), 'chk2=' + r2.replace(' ', '_')]
            if 'VERIFIED' in r1 and 'NOT' not in r1 and r2.startswith('VERIFIED'): os.remove(fn + '.lrat')
        elif os.path.exists(fn + '.lrat'): os.remove(fn + '.lrat')
        open(donef, 'a').write(' '.join(res) + '\n'); print(' '.join(res), flush=True)
