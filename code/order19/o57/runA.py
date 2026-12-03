# Implementation A on the 49 fixed-row classes: fixed-rows subproblem (rows 0..4, all columns), CNF from
# partlift.py, CaDiCaL with LRAT, proof checked by two independent checkers. Resumable (runA_done.txt).
# usage: runA.py T first last
import sys, os, json, time, subprocess
from partlift import build, write
from solve import run
CHK1 = r'..\ord5\lratcheck.exe'; CHK2 = r'..\o5stage\lrat2.exe'
perm = list(range(5)) + [5 + 3 * k + (r + 1) % 3 for k in range(4) for r in range(3)]
def Krows(line):
    rows = []
    for tok in line.split():
        f, a = tok.split(':'); rows.append([int(c) for c in f] + [int(c) for c in a for _ in range(3)])
    return rows
T = float(sys.argv[1]); first, last = int(sys.argv[2]), int(sys.argv[3])
cls = [l.strip() for l in open('fa_classes.txt') if l.strip()]
os.makedirs('runA', exist_ok=True); donef = 'runA_done.txt'
done = {int(l.split()[0]) for l in open(donef)} if os.path.exists(donef) else set()
for c in range(first, min(last, len(cls))):
    done = {int(l.split()[0]) for l in open(donef)} if os.path.exists(donef) else set()
    if c in done: continue
    K = Krows(cls[c]) + [[-1] * 17 for _ in range(12)]
    out, pool = build(19, 7, K, perm, perm, range(5), [])
    cnf = f'runA/c{c}.cnf'; write(out, pool, cnf)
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
