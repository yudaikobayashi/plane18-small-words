"""Hall plane of order 9: find collineations fixing the origin (random GL(4,3) search), then check
the module identity / dim E^g = c_g - 1 / F1-F2 (via tw_coprime.check) for elements of order prime to 3.
(agents/ternary_W2.md)"""
import sys, os, random, itertools
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from inv3_planes import gf, nearfield_plane9, is_plane
from tw_brauer import line_perm
from tw_coprime import perm_order, ppow, check
import tw2_verify as T
random.seed(11)
for v in (0, 1):
    H = nearfield_plane9(v)
    if is_plane(H, 9): break
q, add, mul, zero, one = gf(2)
elems = list(itertools.product(range(3), repeat=2))
eidx = {e: i for i, e in enumerate(elems)}  # gf(2) index order is the same product order (low->high)
pts = [(x, y) for x in range(q) for y in range(q)] + [('inf', m) for m in range(q)] + [('inf', 'v')]
pid = {p: i for i, p in enumerate(pts)}
Lsets = [frozenset(np.nonzero(H[j])[0]) for j in range(91)]
# for each line: its point at infinity
inf_of = {}
for j, L in enumerate(Lsets):
    for p in L:
        if p >= 81: inf_of.setdefault(j, []).append(p)
aff_line = {}
for j, L in enumerate(Lsets):
    a = frozenset(p for p in L if p < 81)
    if a: aff_line[a] = j
def try_mat(M):
    s = np.full(91, -1)
    for x in range(9):
        for y in range(9):
            vec = np.array(list(elems[x]) + list(elems[y]))
            w = M @ vec % 3
            s[pid[(x, y)]] = pid[(eidx[(w[0], w[1])], eidx[(w[2], w[3])])]
    # map infinite points via parallel classes
    for p in range(81, 91):
        js = [j for j, L in enumerate(Lsets) if p in L and len(L - {p}) and min(L - {p}) < 81]
        j = js[0]
        img = frozenset(s[t] for t in Lsets[j] if t < 81)
        if img not in aff_line: return None
        jj = aff_line[img]
        s[p] = [t for t in Lsets[jj] if t >= 81][0]
    if len(set(s.tolist())) != 91: return None
    try:
        line_perm(H, s)
    except KeyError:
        return None
    return s
found = []
for it in range(60000):
    M = np.array([[random.randrange(3) for _ in range(4)] for _ in range(4)])
    if round(np.linalg.det(M)) % 3 == 0: continue
    s = try_mat(M)
    if s is not None:
        found.append(s)
        if len(found) >= 12: break
print('collineations found', len(found), [perm_order(s) for s in found])
# generate products to get various orders
els = list(found)
for a in found:
    for b in found:
        els.append(a[b])
want = {}
for s in els:
    o = perm_order(s)
    for r in (2, 4, 5, 8):
        if o % r == 0 and r not in want:
            want[r] = ppow(s, o // r)
print('orders available', sorted(want))
wd = T.WD(H)
ok = True
out = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'tw2_verify.log'), 'a')
for r, g in sorted(want.items()):
    ok &= T.check_module(f"Hall9", H, wd, g)
    check(f"Hall9 g order {r}", H, g, out)
print('ALL OK' if ok else 'FAIL')
