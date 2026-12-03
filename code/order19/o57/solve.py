# Run cadical on a CNF (time limit), decode a model through the .map file, expand along t-orbits,
# and verify independently by rebuilding the whole plane (incidence matrix) + checking t is a collineation.
# usage: solve.py in.json cnf seconds [lrat]
import sys, json, subprocess, time
import numpy as np
CAD = r'C:\Users\yudai\.elan\toolchains\leanprover--lean4---v4.37.0-rc1\bin\cadical.exe'
def run(cnf, T, lrat=False):
    args = [CAD, '-q', cnf]
    if lrat: args = [CAD, '-q', '--lrat=true', '--binary=false', '--vivify=false', cnf, cnf + '.lrat']  # vivify off: CaDiCaL 3.0.1 emitted satisfied hints with it
    t0 = time.time(); pr = subprocess.Popen(args, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    try: outp, _ = pr.communicate(timeout=T)
    except subprocess.TimeoutExpired:
        pr.kill(); pr.communicate(); return 'UNKNOWN', set(), time.time() - t0
    st = 'UNKNOWN'; model = set()
    for line in outp.splitlines():
        if line.startswith('s '): st = {'s SATISFIABLE': 'SAT', 's UNSATISFIABLE': 'UNSAT'}.get(line.strip(), 'UNKNOWN')
        if line.startswith('v '): model |= {int(v) for v in line[2:].split() if int(v) > 0}
    return st, model, time.time() - t0
def expand(d, mp, model):
    p, mult, rp, cp, K = d['p'], d['mult'], d['rowperm'], d['colperm'], d['K']; m = len(K)
    S = [[set() for _ in range(m)] for _ in range(m)]
    for v, (i, j, x) in mp.items():
        if int(v) in model:
            c = (i, j, x)
            while True:
                S[c[0]][c[1]].add(c[2]); c = (rp[c[0]], cp[c[1]], mult * c[2] % p)
                if c == (i, j, x): break
    return S
def verify(d, S):
    p, mult, rp, cp, K = d['p'], d['mult'], d['rowperm'], d['colperm'], d['K']; m = len(K); n = p - 1
    assert all(len(S[i][j]) == K[i][j] for i in range(m) for j in range(m))
    pts = ['P'] + [('x', c) for c in range(p)] + [(j, g) for j in range(m) for g in range(p)]
    idx = {q: k for k, q in enumerate(pts)}; N = len(pts)
    lines = [[idx[('x', c)] for c in range(p)]]
    for c in range(p): lines.append([idx['P'], idx[('x', c)]] + [idx[(j, c)] for j in range(m)])
    for i in range(m):
        for h in range(p): lines.append([idx[('x', h)]] + [idx[(j, (h + s) % p)] for j in range(m) for s in S[i][j]])
    A = np.zeros((N, N), dtype=np.int32)
    for r, L in enumerate(lines): A[r, L] = 1
    plane = (A @ A.T == np.eye(N, dtype=np.int32) * n + 1).all() and (A.T @ A == np.eye(N, dtype=np.int32) * n + 1).all()
    # t on points: P->P, x_c -> x_{mult c}, (j,g) -> (cp j, mult g)
    tp = [0] * N
    for q, k in idx.items():
        if q == 'P': tp[k] = k
        elif q[0] == 'x': tp[k] = idx[('x', mult * q[1] % p)]
        else: tp[k] = idx[(cp[q[0]], mult * q[1] % p)]
    LS = {frozenset(L) for L in lines}
    tcoll = all(frozenset(tp[x] for x in L) in LS for L in lines)
    return plane, tcoll
if __name__ == '__main__':
    d = json.load(open(sys.argv[1])); cnf = sys.argv[2]; T = float(sys.argv[3])
    st, model, dt = run(cnf, T, 'lrat' in sys.argv)
    print('status', st, 'time', round(dt, 1), flush=True)
    if st == 'SAT':
        mp = json.load(open(cnf + '.map')); S = expand(d, mp, model)
        plane, tc = verify(d, S); print('verify: plane', plane, 't collineation', tc)
