# S-level (lift) test for the (X, Y, matching) combos that survive the K-level test (kxyA/kxyB SAT).
# Rows: 7 fixed rows (X) + the 3 pencil line cycles (K on fixed columns from Y, block cells free).
# impl A: lift7.build3 (CaDiCaL 3.0.1, optional LRAT);  impl B: pencilB.make_generic (pysat Cadical195).
# usage: sXY.py A|B T "x y perm" ...
import sys, os, time
from classes7 import load, NB, F, cp
from combo7 import combine
M = len(cp)
def setup(x, y, perm):
    C = load(); K = combine(C[x], C[y], tuple(int(c) for c in perm))
    pen = [b for b in range(NB) if K[F + 3 * b][0] > 0]
    R = list(range(7)) + [F + 3 * b + k for b in pen for k in range(3)]
    gauge_c = []
    for b in range(NB):
        j = F + 3 * b; r = next((r for r in range(7) if K[r][j] > 0), None)
        if r is not None: gauge_c.append((r, j))
    gauge_r = [(F + 3 * b, 0) for b in pen]
    return K, R, pen, gauge_c, gauge_r
if __name__ == '__main__':
    impl, T = sys.argv[1], float(sys.argv[2])
    for job in sys.argv[3:]:
        x, y, perm = job.split(); x, y = int(x), int(y)
        K, R, pen, gc, gr = setup(x, y, perm); t0 = time.time()
        if impl == 'A':
            from lift7 import build3, write
            from solve7 import run
            KA = [[None] * M for _ in range(M)]
            for i in R:
                for j in range(M):
                    KA[i][j] = K[i][j] if (i < F or j < F) else None
            u = [(r, j, 0, True) for r, j in gc + gr] + [(0, F, 1, True)]
            out, pool = build3(7, 2, KA, cp, cp, R, fullcols=[0], rowsum=19, units=u)
            os.makedirs('sXY', exist_ok=True); fn = f'sXY/{x}_{y}_{perm}.cnf'; write(out, pool, fn)
            lr = 'lrat' in os.environ.get('SXY_LRAT', '')
            st, model, dt = run(fn, T, lrat=lr); os.remove(fn)
        else:
            from pencilB import make_generic
            from pysat.solvers import Solver
            Kc = {}
            for i in R:
                for j in range(M):
                    if i < F or j < F: Kc[(i, j)] = K[i][j]
            cls, pool = make_generic(M, cp, R, Kc, 0, 19, gc + gr)
            with Solver(name='cadical195', bootstrap_with=cls) as s: r = s.solve()
            st = 'SAT' if r else 'UNSAT'; dt = time.time() - t0
        line = f'{x} {y} {perm} | {impl} {st} {dt:.1f}'
        open(f'sXY_done_{impl}.txt', 'a').write(line + '\n'); print(line, flush=True)
