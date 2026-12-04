# f=7 flag: combine a fixed-row class X and a fixed-column class Y (same list, by duality) with a matching
# y of B rows <-> B' columns, and build the rows+columns partial lift (lift7.build2).
import itertools, os, sys
from lift7 import build2, write
from classes7 import load, cp, NB, F
M = len(cp)
def nB(rows): return sum(1 for r in range(1, 7) if 3 in rows[r][:7])
def combine(Xr, Yr, perm):
    """Xr, Yr: 7 x 49 class rows. perm: tuple, perm[k] = index (0-based among Y's B' rows) matched with X's B column k+1."""
    K = [[-1] * M for _ in range(M)]
    for r in range(7): K[r] = list(Xr[r])
    nb = nB(Xr); assert nB(Yr) == nb
    # Y's B' rows (as columns) in order: Y row r with a 3 at Y-label l (1..nb); A' rows
    YB = [r for r in range(1, 7) if 3 in Yr[r][:7]]; YA = [r for r in range(1, 7) if 3 not in Yr[r][:7]]
    # X: B row with 3 at column c (c = 1..nb); A columns nb+1..6
    XBrow = {c: next(r for r in range(1, 7) if Xr[r][c] == 3) for c in range(1, nb + 1)}
    ycol = {0: 0}
    for k in range(nb): ycol[k + 1] = YB[perm[k]]
    for k, r in enumerate(YA): ycol[nb + 1 + k] = r
    # Y labels -> final rows
    psi = {0: 0}
    for c in range(1, nb + 1):
        yr = ycol[c]; lab = Yr[yr][:7].index(3); psi[lab] = XBrow[c]
    for c in range(7):
        yr = Yr[ycol[c]]
        # fixed part consistency
        for lab in range(7):
            if yr[lab] == 3 or lab == 0 or c == 0:
                pass
        for i in range(7):
            pass
        for b in range(NB):
            for k in range(3): K[F + 3 * b + k][c] = yr[F + 3 * b + k]
    # consistency of the fixed x fixed part
    for c in range(7):
        yr = Yr[ycol[c]]
        for lab in range(7):
            v = yr[lab]
            if v == 3: assert K[psi[lab]][c] == 3
        assert sum(1 for i in range(7) if K[i][c] == 3) == (1 if 3 in yr[:7] else 0)
    return K
def units_for(K):
    u = []
    for b in range(NB):
        j = F + 3 * b; r = next((r for r in range(7) if K[r][j] > 0), None)
        if r is not None: u.append((r, j, 0, True))
        i = F + 3 * b; c = next((c for c in range(7) if K[i][c] > 0), None)
        if c is not None: u.append((i, c, 0, True))
    assert K[0][F] == 2; u.append((0, F, 1, True))
    return u
def cnf(K, fn):
    out, pool = build2(7, 2, K, cp, cp, range(7), range(7), units_for(K))
    write(out, pool, fn); return fn, pool.top, len(out)
if __name__ == '__main__':
    from solve7 import run
    C = load(); a, b = int(sys.argv[1]), int(sys.argv[2])
    nb = nB(C[a])
    for perm in itertools.islice(itertools.permutations(range(nb)), 3):
        K = combine(C[a], C[b], perm)
        fn, nv, nc = cnf(K, 'test_combo.cnf')
        st, model, dt = run(fn, float(sys.argv[3]) if len(sys.argv) > 3 else 120)
        print(a, b, perm, nv, nc, st, round(dt, 1), flush=True)
