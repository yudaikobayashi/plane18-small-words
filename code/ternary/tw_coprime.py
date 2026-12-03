"""Collineations of order prime to 3 acting on W = C^perp/E  (agents/ternary_W.md).

Checks on known planes (3 | n), for g of order r (3 does not divide r) and every subgroup K = <g^d>:
  (F1) dim W^K = k_K + 1 - 2 rank_3(C^K)   (k_K = #point orbits of K, C^K = orbit-averaged lines)
  (F2) [W^K] = [diag(|O_i|)] - [<1>]       in W(F3) = Z/4
  (F3) W_K = (W^K)^perp: for prime r with -1 in <3> mod r, dim W_K = j * ord_r(3) and [W_K] = 2j mod 4
       (for r with -1 not in <3>: [W_K] = 0)
Also reports c_K = rank_3(C^K) and whether every line meets every K-orbit in == const (mod 3) points.
usage: python tw_coprime.py [big]
"""
import sys, os, random, math
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from inv3_planes import rref, rowspace, nullspace, sym_diag
from tw_brauer import pg_coords, complement, inv_mod3, witt, form_info, rank3, line_perm
import ctypes
try:
    ctypes.windll.kernel32.SetPriorityClass(ctypes.windll.kernel32.GetCurrentProcess(), 0x40)
except Exception:
    pass

random.seed(1)


def perm_order(s):
    seen = np.zeros(len(s), bool); o = 1
    for i in range(len(s)):
        if not seen[i]:
            c = 0; j = i
            while not seen[j]:
                seen[j] = True; j = s[j]; c += 1
            o = o * c // math.gcd(o, c)
    return o


def ppow(s, e):
    r = np.arange(len(s))
    b = s.copy()
    while e:
        if e & 1: r = b[r]
        b = b[b]; e >>= 1
    return r


def orbits(s):
    N = len(s); lab = -np.ones(N, int); orbs = []
    for i in range(N):
        if lab[i] < 0:
            o = []; j = i
            while lab[j] < 0:
                lab[j] = len(orbs); o.append(j); j = s[j]
            orbs.append(o)
    return orbs, lab


def ordmod(a, r):
    k, x = 1, a % r
    while x != 1:
        x = x * a % r; k += 1
    return k


class WData:
    def __init__(self, A):
        A3 = A.astype(np.int64) % 3
        self.A = A; self.A3 = A3
        self.e0 = rank3(A3)
        Cp = nullspace(A3)
        E = rowspace((A3[1:] - A3[0]) % 3)
        self.Y = complement(E, Cp)
        self.G = (self.Y @ self.Y.T) % 3
        self.Gi = inv_mod3(self.G)

    def action(self, s):
        SY = np.zeros_like(self.Y); SY[:, s] = self.Y
        return (SY @ self.Y.T @ self.Gi) % 3


def check(name, A, g, out, wd=None):
    wd = wd or WData(A)
    r = perm_order(g)
    assert r % 3 != 0
    t = line_perm(A, g)
    S = wd.action(g)
    k = wd.Y.shape[0]
    Wc = form_info(wd.G)[1]
    lines_out = []
    for d in sorted(x for x in range(1, r + 1) if r % x == 0):
        h = ppow(g, d)
        rk = r // d  # order of K
        Sk = wd.action(h)
        # direct fixed space
        Fx = nullspace(((Sk - np.eye(k, dtype=np.int64)) % 3).T)
        dfix = Fx.shape[0]
        cfix = form_info((Fx @ wd.G @ Fx.T) % 3) if dfix else (0, 0)
        # complement W_K = Fx^perp
        Comp = nullspace((Fx @ wd.G) % 3) if dfix else np.eye(k, dtype=np.int64)
        ccomp = form_info((Comp @ wd.G @ Comp.T) % 3) if Comp.shape[0] else (0, 0)
        # formula
        orbs, lab = orbits(h)
        kk = len(orbs)
        lorb, llab = orbits(t if d == 1 else ppow(t, d))
        B = np.zeros((len(lorb), kk), dtype=np.int64)
        for a, lo in enumerate(lorb):
            l = lo[0]
            for p in np.nonzero(A[l])[0]:
                B[a, lab[p]] += 1
        c = rank3(B % 3)
        diag = [len(o) % 3 for o in orbs]
        assert all(diag)
        pred_dim = kk + 1 - 2 * c
        pred_cls = (witt(diag) - 1) % 4
        const = all(len(set(row % 3)) == 1 for row in B)
        msg = None
        if rk > 1:
            pr = [p for p in range(2, rk + 1) if rk % p == 0 and all(p % q for q in range(2, p))]
            note = ''
            if len(pr) == 1 and rk == pr[0]:
                p = pr[0]; o = ordmod(3, p)
                selfdual = any(pow(3, i, p) == p - 1 for i in range(o))
                j = ccomp[0] / o
                predc = (2 * int(j)) % 4 if selfdual else 0
                note = f" | W_K: dim {ccomp[0]} = {j:g}*{o}, [W_K]={ccomp[1]} pred {predc} ({'selfdual' if selfdual else 'pairs'})"
            msg = (f"{name} |K|={rk}: orbits {kk}, c_K={c}, const-mod3={const} | dim W^K={dfix} pred {pred_dim} "
                   f"| [W^K]={cfix[1]} pred {pred_cls} | dimW={k} [W]={Wc}{note}")
            print(msg, flush=True); out.write(msg + '\n'); out.flush()
    return wd


def find_elems(matperm, q, add, mul, z, o, orders, tries=4000):
    got = {}
    for _ in range(tries):
        M = [[random.randrange(q) for _ in range(3)] for _ in range(3)]
        try:
            s = matperm(M, 0)
        except StopIteration:
            continue
        if len(set(s.tolist())) != len(s):
            continue
        ro = perm_order(s)
        for r in orders:
            if r not in got and ro % r == 0:
                got[r] = ppow(s, ro // r)
        if len(got) == len(orders):
            break
    return got


def main():
    out = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'tw_coprime.log'), 'a')
    ks = [2, 3] if 'big' in sys.argv else [2]
    for kq in ks:
        A, matperm, z, o, q, add, mul = pg_coords(kq)
        N = A.shape[0]
        orders = [91, 5, 8, 7, 13, 2] if q == 9 else [757, 7, 13, 2, 4]
        els = find_elems(matperm, q, add, mul, z, o, orders)
        wd = WData(A)
        for r, g in els.items():
            check(f'PG(2,{q}) g order {r}', A, g, out, wd)
    # Hughes plane: order 13 (matrix A of the construction) and an involution
    import w26_hughes9 as hh
    from tw_brauer import hughes  # noqa (only for structure reuse)
    import itertools
    for variant, side, eqform, Aside in itertools.product((0, 1), 'LR', ('yt', 'ty'), 'LR'):
        M = hh.build(variant, side, eqform, Aside)
        if M is not None:
            break
    nm = hh.make_nmul(variant)
    vecs = [v for v in itertools.product(range(hh.q), repeat=3) if any(c != hh.zero for c in v)]
    scal = [a for a in range(hh.q) if a != hh.zero]
    canon, pts = {}, []
    for v in vecs:
        if v in canon: continue
        idx = len(pts); pts.append(v)
        for a in scal:
            w = tuple(nm(a, c) for c in v) if side == 'L' else tuple(nm(c, a) for c in v)
            canon[w] = idx
    def act(Mat):
        perm = np.zeros(91, dtype=np.int64)
        for i, v in enumerate(pts):
            oo = []
            for j in range(3):
                s_ = hh.zero
                for t_ in range(3):
                    c = hh.k_of[Mat[t_][j]]
                    u = nm(v[t_], c) if Aside == 'R' else nm(c, v[t_])
                    s_ = int(hh.add[s_, u])
                oo.append(s_)
            perm[i] = canon[tuple(oo)]
        return perm
    wd = WData(M)
    for nmx, Mat in [('order13', [[0, 1, 0], [0, 0, 1], [1, 1, 0]]), ('involution', [[2, 0, 0], [0, 1, 0], [0, 0, 1]]),
                     ('order8?', [[0, 1, 0], [1, 1, 0], [0, 0, 1]])]:
        s = act(Mat)
        try:
            line_perm(M, s)
        except KeyError:
            print('Hughes', nmx, 'not a collineation'); continue
        if perm_order(s) % 3 == 0:
            print('skip', nmx, perm_order(s)); continue
        check(f'Hughes9 {nmx} (order {perm_order(s)})', M, s, out, wd)
    out.close()


if __name__ == '__main__':
    main()
