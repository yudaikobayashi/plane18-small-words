"""Order-3 collineations and the ternary quotient W = C^perp/E (agents/ternary_W.md).

For a plane A (rows = lines, cols = points, 0/1) of order n with 3 | n and a collineation s of
order 3 (point permutation), compute
  - e0, dim W, Witt class [W] in W(F3) = Z/4
  - Jordan type of s on W (multiplicities of J1, J2, J3)
  - Brauer quotient Br(W) = W^s/(W^s cap (s-1)W): dim, Witt class
  - top form on J3 part: T3 = W/ker(s-1)^2 with beta(x,y) = B(x,(s-1)^2 y): dim, Witt class
  - fixed structure F (fixed points / lines): W_F = C_F^perp/(C_F cap C_F^perp) inside F3^{Fix}
  - Br(C) = proj_Fix(C^s), Br(C^perp), Br(E) dims
usage: python tw_brauer.py [big]
"""
import sys, os, itertools, ctypes
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from inv3_planes import gf, nearfield_plane9, is_plane, rref, rowspace, nullspace, sym_diag
try:
    ctypes.windll.kernel32.SetPriorityClass(ctypes.windll.kernel32.GetCurrentProcess(), 0x40)
except Exception:
    pass
P = 3


def witt(diag):
    d = len(diag)
    det = 1
    for t in diag:
        det = det * t % 3
    return (d if det == 1 else d + 2) % 4


def inv_mod3(G):
    k = G.shape[0]
    M = np.hstack([G % 3, np.eye(k, dtype=np.int64)])
    R, piv = rref(M)
    assert piv[:k] == list(range(k)), 'singular'
    return R[:k, k:] % 3


def complement(base, vecs):
    """rows of vecs that extend span(base) to span(base+vecs)."""
    piv = {}
    def reduce(v):
        v = v.copy() % 3
        for c, r in piv.items():
            if v[c]:
                v = (v - v[c] * r) % 3
        return v
    def add(v):
        nz = np.nonzero(v)[0]
        c = nz[0]
        v = (v * v[c]) % 3  # normalise pivot to 1
        for c2 in list(piv):
            r = piv[c2]
            if r[c]:
                piv[c2] = (r - r[c] * v) % 3
        piv[c] = v
    for v in base:
        v = reduce(v)
        if v.any():
            add(v)
    out = []
    for v in vecs:
        w = reduce(v)
        if w.any():
            add(w)
            out.append(v % 3)
    return np.array(out, dtype=np.int64).reshape(len(out), base.shape[1])


def rank3(M):
    if M.shape[0] == 0:
        return 0
    return rref(M % 3)[0].shape[0]


def form_info(G):
    d = sym_diag(G % 3)
    return len(d), witt(d)


def line_perm(A, s):
    L = [frozenset(np.nonzero(A[j])[0]) for j in range(A.shape[0])]
    idx = {l: j for j, l in enumerate(L)}
    return np.array([idx[frozenset(s[p] for p in l)] for l in L])


def analyse(name, A, s, out):
    N = A.shape[0]
    A3 = A.astype(np.int64) % 3
    s = np.asarray(s)
    t = line_perm(A, s)
    assert all(s[s[s]] == np.arange(N)) and not all(s == np.arange(N))
    fixP = [p for p in range(N) if s[p] == p]
    fixL = [j for j in range(N) if t[j] == j]
    C = rowspace(A3)
    e0 = C.shape[0]
    Cp = nullspace(A3)
    E = rowspace((A3[1:] - A3[0]) % 3)
    Y = complement(E, Cp)
    k = Y.shape[0]
    G = (Y @ Y.T) % 3
    Gi = inv_mod3(G)
    # action on W: row y_i -> y_i permuted: (sy)[s[p]] = y[p]
    SY = np.zeros_like(Y)
    SY[:, s] = Y
    S = (SY @ Y.T @ Gi) % 3  # coords of s(y_i)
    # check: S is an isometry
    assert np.array_equal((S @ G @ S.T) % 3, G)
    I = np.eye(k, dtype=np.int64)
    T = (S - I) % 3
    T2 = (T @ T) % 3
    r1, r2 = rank3(T), rank3(T2)
    assert rank3((T2 @ T) % 3) == 0
    m3 = r2
    m2 = r1 - 2 * r2
    m1 = k - m2 * 2 - m3 * 3
    # Br(W)
    K1 = nullspace(T.T)  # rows c with c T = 0
    H = (K1 @ G @ K1.T) % 3
    br = form_info(H)
    # top form on J3 part: rows c, beta(c,c') = c G (c' T2)^T ; quotient by ker T2
    beta = (G @ T2.T) % 3  # beta(x,y) = x G (y T2)^T = x G T2^T y^T
    assert np.array_equal(beta, beta.T % 3) or True
    bt = form_info(beta)
    symok = np.array_equal(beta % 3, beta.T % 3)
    Wc = form_info(G)
    # fixed structure
    if fixP:
        CF = A3[np.ix_(fixL, fixP)] if fixL else np.zeros((0, len(fixP)), dtype=np.int64)
        CFp = nullspace(CF) if CF.shape[0] else np.eye(len(fixP), dtype=np.int64)
        WF = form_info((CFp @ CFp.T) % 3)
        rCF = rank3(CF)
    else:
        WF, rCF = (0, 0), 0
    # Brauer quotients of codes: proj to Fix of fixed vectors
    def br_code(B):
        # fixed subspace of span(B): solve c B (s-1) = 0
        Bs = np.zeros_like(B)
        Bs[:, s] = B
        D = (Bs - B) % 3
        R = rowspace(B)  # basis
        Rs = np.zeros_like(R); Rs[:, s] = R
        Dk = (Rs - R) % 3
        ker = nullspace(Dk.T)  # combos c with c Dk = 0
        if ker.shape[0] == 0:
            return 0
        F = (ker @ R) % 3
        return rank3(F[:, fixP]) if fixP else 0
    bC, bCp, bE = br_code(C), br_code(Cp), br_code(E)
    msg = (f"{name}: N={N} e0={e0} dimW={k} [W]={Wc[1]} | fixP={len(fixP)} fixL={len(fixL)} "
           f"| Jordan J1,J2,J3 = {m1},{m2},{m3} | Br(W) dim={br[0]} [Br]={br[1]} | "
           f"J3-top dim={bt[0]} [top]={bt[1]} sym={symok} | check [W]==[Br]-[top]: "
           f"{(br[1]-bt[1]) % 4 == Wc[1]} | fixed str: rank C_F={rCF} W_F dim={WF[0]} [W_F]={WF[1]} "
           f"| Br(C)={bC} Br(Cperp)={bCp} Br(E)={bE}")
    print(msg, flush=True)
    out.write(msg + '\n'); out.flush()


# ---------------- planes with coordinates ----------------
def pg_coords(k):
    q, add, mul, zero, one = gf(k)
    pts = []
    for v in itertools.product(range(q), repeat=3):
        if all(x == zero for x in v):
            continue
        f = next(x for x in v if x != zero)
        if f == one:
            pts.append(v)
    pid = {v: i for i, v in enumerate(pts)}
    N = len(pts)
    inv = {a: next(b for b in range(q) if mul[a, b] == one) for a in range(q) if a != zero}
    def norm(v):
        f = next(x for x in v if x != zero)
        return tuple(int(mul[inv[f], x]) for x in v)
    A = np.zeros((N, N), dtype=np.int8)
    for j, l in enumerate(pts):
        for i, x in enumerate(pts):
            s_ = zero
            for a, b in zip(l, x):
                s_ = add[s_, mul[a, b]]
            if s_ == zero:
                A[j, i] = 1
    def matperm(Mx, frob=0):
        # Mx: 3x3 over field indices; point x -> M (x^frob)
        perm = np.zeros(N, dtype=np.int64)
        for i, x in enumerate(pts):
            y = x
            for _ in range(frob):
                y = tuple(int(mul[c, mul[c, c]]) for c in y)
            z = []
            for r in range(3):
                s_ = zero
                for c in range(3):
                    s_ = add[s_, mul[Mx[r][c], y[c]]]
                z.append(int(s_))
            perm[i] = pid[norm(z)]
        return perm
    return A, matperm, zero, one, q, add, mul


def main():
    big = 'big' in sys.argv
    out = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'tw_brauer.log'), 'a')
    for k in ([1, 2, 3] if big else [1, 2]):
        A, matperm, z, o, q, add, mul = pg_coords(k)
        el = [[o, z, z], [z, o, z], [o, z, o]]
        j3 = [[o, o, z], [z, o, o], [z, z, o]]
        idm = [[o, z, z], [z, o, z], [z, z, o]]
        cases = [('elation', el, 0), ('J3', j3, 0)]
        if k == 3:
            cases += [('frobenius', idm, 1), ('frob*J3', j3, 1), ('frob*elation', el, 1)]
        for nm, Mx, fr in cases:
            s = matperm(Mx, fr)
            analyse(f'PG(2,{q}) {nm}', A, s, out)
    # Hall plane order 9: translations, and test shears
    for v in (0, 1):
        H = nearfield_plane9(v)
        if is_plane(H, 9):
            break
    # rebuild point labels as in nearfield_plane9
    q, add, mul, zero, one = gf(2)
    pts = [(x, y) for x in range(q) for y in range(q)] + [('inf', m) for m in range(q)] + [('inf', 'v')]
    pid = {p: i for i, p in enumerate(pts)}
    def tr(a, b):
        s = np.arange(len(pts))
        for (x, y), i in list(pid.items())[:81]:
            s[i] = pid[(int(add[x, a]), int(add[y, b]))]
        return s
    for nm, s in [('translation(1,0)', tr(one, zero)), ('translation(0,1)', tr(zero, one))]:
        analyse(f'Hall9 {nm}', H, s, out)
        analyse(f'dualHall9 {nm}(dual)', H.T.copy(), line_perm(H, s), out)
    # Hughes plane: PGL(3,3) acting on coordinates
    hughes(out)
    out.close()


def hughes(out):
    import w26_hughes9 as hh
    for variant, side, eqform, Aside in itertools.product((0, 1), 'LR', ('yt', 'ty'), 'LR'):
        M = hh.build(variant, side, eqform, Aside)
        if M is not None:
            break
    nm = hh.make_nmul(variant)
    q, add, zero = hh.q, hh.add, hh.zero
    vecs = [v for v in itertools.product(range(q), repeat=3) if any(c != zero for c in v)]
    scal = [a for a in range(q) if a != zero]
    canon, pts = {}, []
    for v in vecs:
        if v in canon:
            continue
        idx = len(pts); pts.append(v)
        for a in scal:
            w = tuple(nm(a, c) for c in v) if side == 'L' else tuple(nm(c, a) for c in v)
            canon[w] = idx
    # lines recomputed exactly as build() does, to get the same row set (order irrelevant)
    Mx = hh.build(variant, side, eqform, Aside)
    # map: our point index = canon index (build uses same canon order)
    k_of = hh.k_of
    def act(Mat):
        perm = np.zeros(91, dtype=np.int64)
        for i, v in enumerate(pts):
            o = []
            for j in range(3):
                s_ = zero
                for t in range(3):
                    c = k_of[Mat[t][j]]
                    u = nm(v[t], c) if Aside == 'R' else nm(c, v[t])
                    s_ = int(add[s_, u])
                o.append(s_)
            perm[i] = canon[tuple(o)]
        return perm
    tests = {'transvection': [[1, 0, 0], [0, 1, 0], [1, 0, 1]],
             'transvection2': [[1, 1, 0], [0, 1, 0], [0, 0, 1]],
             'J3': [[1, 1, 0], [0, 1, 1], [0, 0, 1]]}
    for nmx, Mat in tests.items():
        s = act(Mat)
        try:
            line_perm(Mx, s)
        except KeyError:
            print('Hughes', nmx, 'not a collineation'); continue
        analyse(f'Hughes9 {nmx}', Mx, s, out)
        analyse(f'Hughes9 dual {nmx}', Mx.T.copy(), line_perm(Mx, s), out)


if __name__ == '__main__':
    main()
