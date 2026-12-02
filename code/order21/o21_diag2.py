# diagnostics 2: packing (at-most-once) with a subset of the representatives
import sys, os
D = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, D); sys.path.insert(0, os.path.join(D, 'net5'))
import idle  # noqa
import o21_part as P
sel = sys.argv[1]
orig = P.solve
def solve2(nS, blocks, G, reps, **kw):
    if sel == 'inv': R = [r for r in reps if len(r[0]) > 1]
    else: R = [reps[int(k)] for k in sel.split(',')]
    return orig(nS, blocks, G, R, amo_only=True, symbreak=False, verbose=False)
P.solve = solve2
pi = tuple(int(c) for c in sys.argv[2]) if len(sys.argv) > 2 else (2, 1, 4, 3)
Es = sys.argv[3] if len(sys.argv) > 3 else 'QQQQ'
E = {m + 1: (P.Qr if Es[m] == 'Q' else P.Nr) for m in range(4)}
print(sel, pi, Es, P.order18('sub4', (pi, E), P.pg23()), flush=True)
