# CaDiCaL runner (same settings as agents/o57/solve.py: LRAT text, --vivify=false for checkable LRAT).
import subprocess, time
CAD = r'C:\Users\yudai\.elan\toolchains\leanprover--lean4---v4.37.0-rc1\bin\cadical.exe'
def run(cnf, T, lrat=False):
    args = [CAD, '-q', cnf]
    if lrat: args = [CAD, '-q', '--lrat=true', '--binary=false', '--vivify=false', cnf, cnf + '.lrat']
    t0 = time.time(); pr = subprocess.Popen(args, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    try: outp, _ = pr.communicate(timeout=T)
    except subprocess.TimeoutExpired:
        pr.kill(); pr.communicate(); return 'UNKNOWN', set(), time.time() - t0
    st = 'UNKNOWN'; model = set()
    for line in outp.splitlines():
        if line.startswith('s '): st = {'s SATISFIABLE': 'SAT', 's UNSATISFIABLE': 'UNSAT'}.get(line.strip(), 'UNKNOWN')
        if line.startswith('v '): model |= {int(v) for v in line[2:].split() if int(v) > 0}
    return st, model, time.time() - t0
