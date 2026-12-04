# f=1 K-level "cross" test, implementation B (unary CNF via kgenB + CaDiCaL LRAT).  Same model as kcross1.py:
# rows R = i0 + 5 line cycles through orbit(P) (c = 2,1,1,1,1), columns Cs = j0 + 5 point cycles on orbit(l)
# (a = 2,1,1,1,1); t-symmetric K; cells (rho, beta) with rho < 5 or beta < 5 modelled, others unknown.
# Entry bounds (valid): e <= 4 (row/column norm 25 with a nonzero fixed entry), c_rho * e <= 7 - a_beta and
# a_beta * e <= 7 - c_rho (column j0 / row i0 inner products).
import sys, os
from kpencilB import Enc, write, solve_check
from kgenB import build
def model(NB=16, C=[2, 1, 1, 1, 1] + [0] * 11, n=18):
    M = 1 + 3 * NB; E = Enc(); trip = {}; nn = n
    big = 4 if n == 18 else 7
    def T3(r, b):
        if (r, b) not in trip:
            ub = big
            if C[r]: ub = min(ub, (7 - C[b]) // C[r])
            if C[b]: ub = min(ub, (7 - C[r]) // C[b])
            trip[(r, b)] = [E.entry(('t', r, b, k), ub) for k in range(3)]
        return trip[(r, b)]
    cells = [[None] * M for _ in range(M)]
    for i in range(M):
        for j in range(M):
            if i == 0 and j == 0: cells[i][j] = 1
            elif i == 0: cells[i][j] = C[(j - 1) // 3]
            elif j == 0: cells[i][j] = C[(i - 1) // 3]
            else:
                r, rot = (i - 1) // 3, (i - 1) % 3; b, k = (j - 1) // 3, (j - 1) % 3
                if r < 5 or b < 5: cells[i][j] = T3(r, b)[(k - rot) % 3]
    build(E, cells, n=nn); return E
if __name__ == '__main__':
    os.makedirs('kB', exist_ok=True)
    if len(sys.argv) > 2 and sys.argv[2] == 'ctrl9':
        E = model(4, [2, 1, 0, 0], 9); write(E, 'kB/ctrl9cross.cnf')
        from solve7 import run; print('PG(2,9) cross control (B):', run('kB/ctrl9cross.cnf', 600)[0]); sys.exit()
    E = model(); fn = 'kB/cross1.cnf'; write(E, fn)
    res, model_ = solve_check(fn, float(sys.argv[1]))
    print('f=1 K-level cross (B):', E.pool.top, len(E.cls), *res, flush=True)
