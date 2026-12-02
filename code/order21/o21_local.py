# Local test at the sigma-fixed non-S points: enumerate the sigma-invariant partitions of S into blocks
# (S-lines) that are allowed at each fixed representative (forced incidences with the fixed blocks).
# If some fixed point has no admissible partition the configuration is impossible by a hand-checkable argument.
import sys, os, itertools
D_ = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, D_); sys.path.insert(0, os.path.join(D_, 'net5'))
import idle  # noqa
import o21_part as P
cap = {}
def fake(nS, blocks, G, reps, **kw):
    cap.update(nS=nS, blocks=blocks, G=G, reps=reps); return True, 0.0, None
P.solve = fake

def local(case, prm, extra=None, show=False):
    r = P.order18(case, prm, extra) if extra else P.order18(case, prm)
    if isinstance(r, str) and r.startswith('bad'): return r
    nS, blocks, G, reps = cap['nS'], cap['blocks'], cap['G'], cap['reps']
    sig = G[7]; bidx = {B: i for i, B in enumerate(blocks)}
    sB = [bidx[frozenset(sig[x] for x in B)] for B in blocks]
    out = []
    for (H, forced) in reps:
        if len(H) == 1: continue
        # sigma-orbits of blocks allowed: fixed ones per forced; non-fixed orbits must be pairwise disjoint
        allowed = []
        for i, B in enumerate(blocks):
            if sB[i] == i:
                if forced.get(i, 0): allowed.append((i,))
            elif i < sB[i] and i < sB[sB[i]]:
                o = (i, sB[i], sB[sB[i]])
                if not (blocks[o[0]] & blocks[o[1]]) and not (blocks[o[0]] & blocks[o[2]]) and not (blocks[o[1]] & blocks[o[2]]):
                    allowed.append(o)
        base = set().union(*[blocks[i] for i, v in forced.items() if v]) if any(forced.values()) else set()
        assert sum(len(blocks[i]) for i, v in forced.items() if v) == len(base)  # forced blocks disjoint
        cand = [o for o in allowed if len(o) == 3 and not (set().union(*[blocks[i] for i in o]) & base)]
        cover = [frozenset().union(*[blocks[i] for i in o]) for o in cand]
        rest = frozenset(range(nS)) - base
        # count exact covers of rest by cover-sets (DFS on smallest point)
        cnt = 0; ex = None
        def dfs(left, used):
            nonlocal cnt, ex
            if cnt >= 100000: return
            if not left:
                cnt += 1
                if ex is None: ex = list(used)
                return
            x = min(left)
            for k, C in enumerate(cover):
                if x in C and C <= left:
                    used.append(k); dfs(left - C, used); used.pop()
        dfs(rest, [])
        out.append(cnt)
    return out

if __name__ == '__main__':
    print('sub4: number of sigma-invariant partitions at the 9 fixed non-S points', flush=True)
    extra = P.pg23()
    for pi in itertools.permutations([1, 2, 3, 4]):
        if any(pi[i] == i + 1 for i in range(4)): continue
        for Es in itertools.product([P.Qr, P.Nr], repeat=4):
            E = dict(zip([1, 2, 3, 4], Es))
            r = local('sub4', (pi, E), extra)
            print('sub4 pi', pi, 'E', ''.join('Q' if e == P.Qr else 'N' for e in Es), r, flush=True)
    for f in [(0, 1, 2, 3), (0, 1, 2, 4)]:
        print('sub1', f, local('sub1', f), flush=True)
    for a in [(0, 1, 2, 3), (0, 1, 2, 4)]:
        print('flag7_4', a, local('flag7_4', a), flush=True)
