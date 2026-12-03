# Independent check of a saved trace: pairwise-balanced (every pair of S in exactly one block),
# every point on n+1 blocks, every block of type (u,v) with u = v mod 3 and u+v >= 2.
import sys, json, itertools
from collections import Counter
n = int(sys.argv[1]); D = json.load(open(sys.argv[2])); a, b = D['a'], D['b']; Bl = [set(B) for B in D['blocks']]
S = range(a + b)
pair = Counter(frozenset(p) for B in Bl for p in itertools.combinations(sorted(B), 2))
assert all(pair[frozenset(p)] == 1 for p in itertools.combinations(S, 2)) and len(pair) == (a + b) * (a + b - 1) // 2
assert all(sum(1 for B in Bl if x in B) == n + 1 for x in S)
ty = Counter((sum(1 for x in B if x < a), sum(1 for x in B if x >= a)) for B in Bl)
assert all((u - v) % 3 == 0 and u + v >= 2 for u, v in ty)
print('ok', (a, b), 'blocks', len(Bl), dict(sorted(ty.items())))
