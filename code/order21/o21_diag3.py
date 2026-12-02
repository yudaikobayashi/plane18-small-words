# diagnostics 3: packing (at-most-once) with only the sigma-fixed representatives, for sub1 / flag7_4 / flag7_1
import sys, os, itertools
D = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, D); sys.path.insert(0, os.path.join(D, 'net5'))
import idle  # noqa
import o21_part as P
orig = P.solve
mode = ['inv']
def solve2(nS, blocks, G, reps, **kw):
    R = [r for r in reps if len(r[0]) > 1]
    return orig(nS, blocks, G, R, amo_only=True, symbreak=False, verbose=False)
P.solve = solve2
for f in [(0, 1, 2, 3), (0, 1, 2, 4)]:
    print('sub1', f, P.order18('sub1', f), flush=True)
for a in [(0, 1, 2, 3), (0, 1, 2, 4)]:
    print('flag7_4', a, P.order18('flag7_4', a), flush=True)
subs = [frozenset(c) for r in range(4) for c in itertools.combinations(range(7), r)]
canon = set(); n = 0
for A in itertools.product(subs, repeat=3):
    if sum(map(len, A)) != 3: continue
    forms = []
    for c in range(1, 7):
        B = [frozenset(c * x % 7 for x in X) for X in A]
        for k in range(3):
            R = B[k:] + B[:k]; forms.append(tuple(tuple(sorted(X)) for X in R))
    key = min(forms)
    if key in canon: continue
    canon.add(key)
    r = P.order18('flag7_1', A)
    if not r.startswith('bad'): n += 1; print('flag7_1', [sorted(X) for X in A], r, flush=True)
print('flag7_1/flag1 admissible S-configurations:', n)
