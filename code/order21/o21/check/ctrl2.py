# Harder positive controls on PG(2,16) (m = 39, 3 fixed orbits, 12 cycles) for both full-K implementations:
# fixed rows + fixed columns known, plus the true K on a fraction 1/d of the other cells (d = 4, 8), rest free.
# Expected SAT; the F model is decoded and re-checked in integers.
import sys, os, json
HERE = os.path.dirname(os.path.abspath(__file__)); O21 = os.path.join(HERE, '..', 'o21'); sys.path.insert(0, HERE)
import kfullF
import kfullB
d = json.load(open(os.path.join(O21, 'pg16.json'))); K = d['K']; m = d['m']; pi = d['pi']; fx = d['fixed']
kn = {(i, j): K[i][j] for i in range(m) for j in range(m) if i in fx or j in fx}
T = float(sys.argv[1]) if len(sys.argv) > 1 else 900
for dd in (4, 8):
    known = {**kn, **{(i, j): K[i][j] for i in range(m) for j in range(m) if (i * 7 + j * 3) % dd == 0}}
    st, dt, extra = kfullF.solve(kfullF.Model(16, pi, pi, known), 'c2', T, check=False)
    print(f'PG(2,16) fixed rows+cols + 1/{dd} of other cells known, impl F: {st} {dt:.1f}s{extra}', flush=True)
    E, _, _ = kfullB.model(16, pi, pi, known)
    st, dt, extra = kfullB.solve(E, 'c2', T, check=False)
    print(f'PG(2,16) fixed rows+cols + 1/{dd} of other cells known, impl B: {st} {dt:.1f}s{extra}', flush=True)
