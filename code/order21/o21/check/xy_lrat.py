# Task 1b(i): re-run the 926 (X, Y, matching) K-level jobs of o21/kxyB.py (same CNF, imported unchanged)
# with LRAT proofs (CaDiCaL --vivify=false) checked by two independent checkers.  Resumable: xyL_done_<part>.txt.
# usage: python xy_lrat.py part nparts timeout
import sys, os, time, glob, itertools, subprocess
HERE = os.path.dirname(os.path.abspath(__file__)); O21 = os.path.join(HERE, '..', 'o21')
sys.path.insert(0, O21); os.chdir(O21)          # o21 modules read their data files relative to cwd
from kxyB import model
from kpencilB import write
from classes7 import load
from combo7 import combine, nB
CAD = r'C:\Users\yudai\.elan\toolchains\leanprover--lean4---v4.37.0-rc1\bin\cadical.exe'
CHK1 = os.path.join(HERE, '..', 'ord5', 'lratcheck.exe'); CHK2 = os.path.join(HERE, '..', 'o5stage', 'lrat2.exe')
S16 = [5, 31, 35, 43, 47, 48, 50, 51, 53, 55, 57, 58, 66, 68, 69, 73]
def jobs(C):
    J = []
    for x in S16:
        for y in S16:
            if nB(C[x]) != nB(C[y]): continue
            for perm in itertools.permutations(range(nB(C[x]))): J.append((x, y, perm))
    return J
def cad(fn, T):
    t0 = time.time()
    pr = subprocess.Popen([CAD, '-q', '--lrat=true', '--binary=false', '--vivify=false', fn, fn + '.lrat'],
                          stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    try: out, _ = pr.communicate(timeout=T)
    except subprocess.TimeoutExpired: pr.kill(); pr.communicate(); return 'UNKNOWN', time.time() - t0
    st = 'UNKNOWN'
    for l in out.splitlines():
        if l.startswith('s '): st = {'s SATISFIABLE': 'SAT', 's UNSATISFIABLE': 'UNSAT'}.get(l.strip(), 'UNKNOWN')
    return st, time.time() - t0
if __name__ == '__main__':
    part, nparts, T = int(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3])
    C = load(); J = jobs(C); assert len(J) == 926, len(J)
    donef = os.path.join(HERE, f'xyL_done_{part}.txt')
    done = {l.split('|')[0].strip() for f in glob.glob(os.path.join(HERE, 'xyL_done_*.txt')) for l in open(f)}
    for idx, (x, y, perm) in enumerate(J):
        if idx % nparts != part: continue
        key = f'{x} {y} {"".join(map(str, perm))}'
        if key in done: continue
        E = model(combine(C[x], C[y], perm)); fn = os.path.join(HERE, 'tmp', f'xyL{idx}.cnf'); write(E, fn)
        st, dt = cad(fn, T); extra = ''
        if st == 'UNSAT':
            sz = os.path.getsize(fn + '.lrat')
            r1 = subprocess.run([CHK1, fn, fn + '.lrat'], capture_output=True, text=True).stdout.strip()
            r2 = subprocess.run([CHK2, fn, fn + '.lrat'], capture_output=True, text=True).stdout.strip()
            ok1 = 'VERIFIED' in r1 and 'NOT' not in r1; ok2 = r2.startswith('VERIFIED')
            extra = f' lrat={sz} chk1={"OK" if ok1 else r1.replace(" ", "_")} chk2={"OK" if ok2 else r2.replace(" ", "_")}'
        for f in (fn, fn + '.lrat'):
            if os.path.exists(f): os.remove(f)
        line = f'{key} | {st} {dt:.1f}{extra}'
        open(donef, 'a').write(line + '\n'); print(line, flush=True)
