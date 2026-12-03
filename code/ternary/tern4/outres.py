# Outside-point test for a trace linear space on the support S of a C3^perp word.
# For a block B (= line meeting S, |B| = k), the n+1-k points of B outside S each give a
# partition of S \ B into blocks disjoint from B, and every block disjoint from B lies in
# exactly one of these partitions (it meets the line B in one point, outside S).
# So: the blocks disjoint from B must be resolvable into n+1-k exact covers of S \ B,
# each with at most n blocks.  CP-SAT per block, 1 worker.
# usage: outres.py n trace.json [timelimit_per_block] [only_types e.g. 06,14]
import sys, json, time
from collections import Counter
from ortools.sat.python import cp_model
n = int(sys.argv[1]); D = json.load(open(sys.argv[2])); tl = float(sys.argv[3]) if len(sys.argv) > 3 else 60
a = D['a']; blocks = [frozenset(B) for B in D['blocks']]
S = set().union(*blocks)
def typ(B): return (sum(1 for x in B if x < a), sum(1 for x in B if x >= a))
only = set(sys.argv[4].split(',')) if len(sys.argv) > 4 else None
# one representative per (type, multiset of types of disjoint blocks) to save time
done = {}
for B in sorted(blocks, key=lambda B: (typ(B), sorted(B))):
    t = typ(B)
    if only and f'{t[0]}{t[1]}' not in only: continue
    dis = [C for C in blocks if not (C & B)]
    key = (t, tuple(sorted(Counter(typ(C) for C in dis).items())))
    k = len(B); r = n + 1 - k; rest = sorted(S - B)
    m = cp_model.CpModel()
    x = {(i, j): m.NewBoolVar('') for i in range(len(dis)) for j in range(r)}
    for i in range(len(dis)): m.AddExactlyOne(x[i, j] for j in range(r))
    for j in range(r):
        for p in rest: m.AddExactlyOne(x[i, j] for i, C in enumerate(dis) if p in C)
        m.Add(sum(x[i, j] for i in range(len(dis))) <= n)
    # symmetry: the block containing rest[0] in class j is ordered by j
    cs = [i for i, C in enumerate(dis) if rest[0] in C]
    idxv = [m.NewIntVar(0, len(dis), '') for j in range(r)]
    for j in range(r): m.Add(idxv[j] == sum(i * x[i, j] for i in cs))
    for j in range(r - 1): m.Add(idxv[j] < idxv[j + 1])
    sv = cp_model.CpSolver(); sv.parameters.num_workers = 1; sv.parameters.max_time_in_seconds = tl
    t0 = time.time(); st = sv.Solve(m)
    print(f'block {sorted(B)} type {t}: disjoint blocks {len(dis)}, classes {r}: {sv.StatusName(st)} {time.time()-t0:.1f}s', flush=True)
    if st == cp_model.INFEASIBLE:
        print('  disjoint block types:', dict(Counter(typ(C) for C in dis)), flush=True)
