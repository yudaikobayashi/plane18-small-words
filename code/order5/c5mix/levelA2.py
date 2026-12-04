"""levelA2.py -- independent enumeration of level A (numpy, generic block arithmetic from the explicit
net action of net.from_rows), to compare with 'c5mix levelA'.
Level A = M row (sig_0 = 0, sig_1, sig_2, phM: H -> {0..p}) such that, with F = Mf_0..2 fixed,
  mu and g.mu share 0 blocks if c(g) = 0 (g != e) else 3;   Mf_k and mu share 0 blocks if k = 0 else 3.
Each mu lies on one block per class, so 'common blocks' = number of classes where the blocks agree.
Per-coset prefilter: the (Mf_0, mu) and (mu, h^a mu) counts are sums of non-negative per-coset terms with
target 0, so each coset term must be 0 (these are computed generically too).
usage: python levelA2.py p levelA_p.txt   (compares the set with the C++ file)
"""
import sys, itertools
import numpy as np
from net import from_rows, compose, power

p = int(sys.argv[1]); NH = 3 * p; g6 = p + 1
# a dummy partial net just for block action and classes (rows irrelevant for perms/classes)
N0 = from_rows(p, 0, 0, [0] * NH, [])
B = N0.B
GB = []
for c in range(3):
    for a in range(p):
        GB.append(np.array(compose(power(N0.hb, a), power(N0.jb, c))))
GP = []
for c in range(3):
    for a in range(p):
        GP.append(compose(power(N0.hp, a), power(N0.jp, c)))
bcls = np.array(N0.bcls)
NK = bcls.max() + 1
# block names in from_rows order
Ridx = lambda g: 3 + g
Uidx = lambda x, v: 3 + NH + x * g6 + v
assert B == 3 + NH + NH * g6
# F points: indices 0..2 ; their block-by-class arrays from the dummy net (F rows do not depend on M)
Fcls = []
for k in range(3):
    arr = np.full(NK, -1)
    for b in N0.onpt[k]: arr[bcls[b]] = b
    assert (arr >= 0).all()
    Fcls.append(arr)
mk = lambda a, c: a % p + p * (c % 3)

# per-coset prefilter: candidate f on coset c (positions x = a + p c)
def coset_cands(c):
    out = []
    xs = [mk(a, c) for a in range(p)]
    for f in itertools.product(range(g6), repeat=p):
        ids = np.array([Uidx(x, f[a]) for a, x in enumerate(xs)])
        # (Mf_0, mu) restricted to these classes
        if any(Fcls[0][bcls[b]] == b for b in ids): continue
        ok = True
        for a in range(1, p):
            img = GB[mk(a, 0)][ids]                       # h^a mu's blocks in the classes h^a(coset) = coset
            d = {bcls[b]: b for b in ids}
            if any(d.get(bcls[b]) == b for b in img): ok = False; break
        if ok: out.append(f)
    return out

C = [coset_cands(c) for c in range(3)]
print('coset candidates', [len(x) for x in C], flush=True)
# all triples
T0, T1, T2 = (np.array(x, dtype=np.int16) for x in C)
n0, n1, n2 = len(T0), len(T1), len(T2)
idx = np.indices((n0, n1, n2)).reshape(3, -1)
phi = np.zeros((idx.shape[1], NH), dtype=np.int16)
for c, (T, I) in enumerate(zip((T0, T1, T2), idx)):
    for a in range(p): phi[:, mk(a, c)] = T[I][:, a]
n = phi.shape[0]
res = set()
for s1 in range(p):
    for s2 in range(p):
        sig = [0, s1, s2]
        ids = np.zeros((n, NH + 3), dtype=np.int32)
        for i in range(3): ids[:, i] = Ridx(mk(sig[i], i))
        for x in range(NH): ids[:, 3 + x] = Uidx(x, 0) + phi[:, x]
        bycls = np.full((n, NK), -1, dtype=np.int32)
        rows = np.arange(n)[:, None]
        bycls[rows, bcls[ids]] = ids
        assert (bycls >= 0).all()
        good = np.ones(n, dtype=bool)
        for k in range(3):
            cnt = (bycls == Fcls[k][None, :]).sum(1)
            good &= cnt == (0 if k == 0 else 3)
        for g in range(1, NH):
            img = GB[g][ids]
            other = np.full((n, NK), -1, dtype=np.int32)
            other[rows, bcls[img]] = img
            cnt = (bycls == other).sum(1)
            good &= cnt == (0 if g // p == 0 else 3)
        for r in np.nonzero(good)[0]:
            res.add('%d %d ' % (s1, s2) + ' '.join(map(str, phi[r])))
print('levelA2 p=%d count=%d' % (p, len(res)))
cpp = set(l.strip() for l in open(sys.argv[2]) if l.strip())
print('C++ count', len(cpp), 'equal sets:', cpp == res)
