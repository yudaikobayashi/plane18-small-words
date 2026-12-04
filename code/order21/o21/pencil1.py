# f=1 flag (t fixes only P and l, P on l), implementation A, pencil subproblem:
# rows = i0 (orbit of l) + the 5 line-orbit 3-cycles through the tau-orbit of P (column j0 type (1; 2,1,1,1,1)).
# Index: orbit 0 = j0 / i0 (t-fixed), orbits 1+3b+r (b = 0..15) 3-cycles.
# Known: row i0 = (1 at j0; column cycles 0..4 with a = 2,1,1,1,1; others 0); K_{cycle b, j0} = 2,1,1,1,1 (b=0..4).
# Everything else free.  Exact: row pairs (16 rows) over all columns, column pairs (j0, *); others <= 1; row sums 19.
import sys, os, subprocess
from lift7 import build3, write
from solve7 import run
NB = 16; M = 1 + 3 * NB
cp = [0] + [1 + 3 * (k // 3) + (k % 3 + 1) % 3 for k in range(M - 1)]
def problem():
    K = [[None] * M for _ in range(M)]
    K[0] = [1] + [v for b in range(NB) for v in [(2 if b == 0 else 1 if b < 5 else 0)] * 3]
    assert sum(K[0]) == 19 and sum(x * x for x in K[0]) == 25
    R = [0] + [1 + 3 * b + k for b in range(5) for k in range(3)]
    for i in R[1:]:
        K[i] = [None] * M; K[i][0] = 2 if i < 4 else 1
    u = [(0, 1 + 3 * b, 0, True) for b in range(5)] + [(0, 1, 1, True)] + [(1 + 3 * b, 0, 0, True) for b in range(5)]
    return K, R, u
if __name__ == '__main__':
    T = float(sys.argv[1]); lrat = 'lrat' in sys.argv
    K, R, u = problem()
    out, pool = build3(7, 2, K, cp, cp, R, fullcols=[0], rowsum=19, units=u)
    os.makedirs('p1', exist_ok=True); fn = 'p1/f1.cnf'; write(out, pool, fn)
    print('vars', pool.top, 'clauses', len(out), flush=True)
    st, model, dt = run(fn, T, lrat=lrat)
    print('f=1 pencil:', st, round(dt, 1), flush=True)
