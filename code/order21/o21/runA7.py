# Implementation A on the fa7 classes (flag f=7): fixed rows only (7 rows, all 49 columns), CNF from lift7.py,
# CaDiCaL LRAT checked by two checkers. Resumable via runA7_done.txt.  usage: runA7.py T first last
# Normalisation (valid, see o21.md): per column 3-cycle b, the first fixed row with a_r(b) > 0 has 0 in S at the
# first column of b (shift gauge g_{pi j} = 2 g_j); then multiplier: S_{i0, col 7} = {0,1} (block 0 has a0 = 2).
import sys, os, subprocess
from lift7 import build, write
from solve7 import run
from classes7 import load, cp, NB, F
CHK1 = r'..\ord5\lratcheck.exe'; CHK2 = r'..\o5stage\lrat2.exe'
def units_for(rows):
    u = []
    for b in range(NB):
        j = F + 3 * b
        r = next((r for r in range(7) if rows[r][j] > 0), None)
        if r is not None: u.append((r, j, 0, True))
    assert rows[0][F] == 2; u.append((0, F, 1, True))
    return u
def cnf_for(c, rows, tag='runA7'):
    K = rows + [[-1] * len(cp) for _ in range(len(cp) - 7)]
    rp = list(range(7)) + [7 + 3 * (k // 3) + (k % 3 + 1) % 3 for k in range(len(cp) - 7)]  # rows >= 7 dummy cycles
    out, pool = build(7, 2, K, rp, cp, range(7), units_for(rows))
    os.makedirs(tag, exist_ok=True); fn = f'{tag}/c{c}.cnf'; write(out, pool, fn); return fn
if __name__ == '__main__':
    T = float(sys.argv[1]); first, last = int(sys.argv[2]), int(sys.argv[3])
    C = load(); donef = 'runA7_done.txt'
    for c in range(first, min(last, len(C))):
        done = {int(l.split()[0]) for l in open(donef)} if os.path.exists(donef) else set()
        if c in done: continue
        cnf = cnf_for(c, C[c])
        st, model, dt = run(cnf, T, lrat=True)
        res = [str(c), st, f'{dt:.1f}']
        if st == 'UNSAT':
            sz = os.path.getsize(cnf + '.lrat')
            r1 = subprocess.run([CHK1, cnf, cnf + '.lrat'], capture_output=True, text=True).stdout.strip()
            r2 = subprocess.run([CHK2, cnf, cnf + '.lrat'], capture_output=True, text=True).stdout.strip()
            res += [f'lrat_bytes={sz}', 'chk1=' + r1.replace(' ', '_'), 'chk2=' + r2.replace(' ', '_')]
            if 'VERIFIED' in r1 and 'NOT' not in r1 and r2.startswith('VERIFIED'): os.remove(cnf + '.lrat')
        elif os.path.exists(cnf + '.lrat'): os.remove(cnf + '.lrat')
        open(donef, 'a').write(' '.join(res) + '\n'); print(' '.join(res), flush=True)
