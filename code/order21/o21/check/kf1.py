# Extra (new): full K-level system for the f = 1 flag case of 7:3.
# Orbits: 0 = the fixed orbit (P's orbit as column j0, l's orbit as row i0), 1 + 3b + r (b = 0..15) the 3-cycles.
# H3 (o21.md): row i0 = 1 on j0 and blocks {2,1,1,1,1} (five column cycles, value constant on a cycle), column j0
# dually.  Labels of cycles are free, so this single instance is the whole f = 1 case at the K level.
# usage: python kf1.py F|B T
import sys, os
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
NB = 16; m = 1 + 3 * NB
pi = [0] + [1 + 3 * b + (r + 1) % 3 for b in range(NB) for r in range(3)]
vals = [2, 1, 1, 1, 1] + [0] * 11
known = {(0, 0): 1}
for b in range(NB):
    for r in range(3):
        known[(0, 1 + 3 * b + r)] = vals[b]; known[(1 + 3 * b + r, 0)] = vals[b]
if __name__ == '__main__':
    impl, T = sys.argv[1], float(sys.argv[2])
    if impl == 'F':
        from kfullF import Model, solve
        st, dt, extra = solve(Model(18, pi, pi, known), 'f1', T, check=True)
    else:
        from kfullB import model, solve
        E, _, _ = model(18, pi, pi, known); st, dt, extra = solve(E, 'f1', T)
    line = f'f1 full K-level impl {impl} | {st} {dt:.1f}{extra}'
    open(os.path.join(HERE, 'kf1_done.txt'), 'a').write(line + '\n'); print(line, flush=True)
