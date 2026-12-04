# f=7 flag: rows = 7 fixed lines + the 3 line-orbit 3-cycles through P (pencil of the tau-orbit of P).
# K of the cycle rows on block columns is free; column j0 complete (exact).  Test driver.
import itertools, sys
from lift7 import build3, write
from classes7 import load, cp, NB, F
from combo7 import combine, nB
from solve7 import run
M = len(cp)
def pencil_K(Xr, Yr, perm):
    K = combine(Xr, Yr, perm)
    cyc = [b for b in range(NB) if K[F + 3 * b][0] > 0]
    R = list(range(7)) + [F + 3 * b + k for b in cyc for k in range(3)]
    for b in cyc:
        for k in range(3):
            i = F + 3 * b + k
            for j in range(F, M): K[i][j] = None
    return K, R, cyc
def units(K, cyc):
    u = []
    for b in range(NB):
        j = F + 3 * b; r = next((r for r in range(7) if K[r][j] > 0), None)
        if r is not None: u.append((r, j, 0, True))
    for b in cyc: u.append((F + 3 * b, 0, 0, True))
    u.append((0, F, 1, True))
    return u
if __name__ == '__main__':
    C = load(); a, b, T = int(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3])
    for perm in itertools.islice(itertools.permutations(range(nB(C[a]))), 2):
        K, R, cyc = pencil_K(C[a], C[b], perm)
        out, pool = build3(7, 2, K, cp, cp, R, fullcols=[0], rowsum=19, units=units(K, cyc))
        write(out, pool, 'test_pencil.cnf')
        st, model, dt = run('test_pencil.cnf', T)
        print(a, b, perm, 'cyc', cyc, pool.top, len(out), st, round(dt, 1), flush=True)
