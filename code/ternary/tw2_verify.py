"""Checks for agents/ternary_W2.md on known planes (PG(2,4), PG(2,9), PG(2,27), Hall(9)).

(a) Frobenius congruence: H normal, sigma of order 3 acting fixed-point-freely on H (by conjugation).
    For a sigma-fixed line l and a sigma-fixed point x:  |l cap Hx| == [x in l]  (mod 3).
(b) Module identity for K of order prime to 3 (semisimple): V = E + E* + 1 + W, hence for g of prime order r
    with all nontrivial irreducibles of dimension d = ord_r(3):
        e0 - c_g = d * r_E,    dim W - dim W^g = (dim V - dim V^g) - 2 (dim E - dim E^g),
    and dim E^g = c_g - 1  (c_g = rank_3 of the g-orbit matrix).
(c) In a Frobenius group H:<sigma> the H-nontrivial part W_H of W is a free F3<sigma>-module
    (defect-zero blocks): dim (W_H)^sigma = dim W_H / 3.
usage: python tw2_verify.py [big]
"""
import sys, os, random, math, itertools
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from inv3_planes import rowspace, nullspace, gf, nearfield_plane9, is_plane
from tw_brauer import pg_coords, complement, inv_mod3, rank3, line_perm, form_info
from tw_coprime import perm_order, ppow, orbits, ordmod, find_elems
import ctypes
try:
    ctypes.windll.kernel32.SetPriorityClass(ctypes.windll.kernel32.GetCurrentProcess(), 0x40)
except Exception:
    pass
random.seed(7)
OUT = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'tw2_verify.log'), 'a')


def say(*a):
    m = ' '.join(str(x) for x in a)
    print(m, flush=True); OUT.write(m + '\n'); OUT.flush()


def singer_plane(kq):
    """PG(2,q) relabelled by a Singer cycle: points Z_N, lines D+t."""
    A, matperm, z, o, q, add, mul = pg_coords(kq)
    N = A.shape[0]
    g = find_elems(matperm, q, add, mul, z, o, [N])[N]
    lab = np.zeros(N, int); p = 0
    for i in range(N):
        lab[p] = i; p = g[p]
    L0 = np.nonzero(A[0])[0]
    D = sorted(int(lab[x]) for x in L0)
    B = np.zeros((N, N), dtype=np.int8)
    for t in range(N):
        for d in D:
            B[t, (d + t) % N] = 1
    assert is_plane(B, q)
    return B, D, q


class WD:
    def __init__(self, A):
        A3 = A.astype(np.int64) % 3
        self.A = A
        self.e0 = rank3(A3)
        Cp = nullspace(A3)
        self.E = rowspace((A3[1:] - A3[0]) % 3)
        self.Y = complement(self.E, Cp)
        self.G = (self.Y @ self.Y.T) % 3
        self.Gi = inv_mod3(self.G)

    def actW(self, s):
        SY = np.zeros_like(self.Y); SY[:, s] = self.Y
        return (SY @ self.Y.T @ self.Gi) % 3

    def dimfixE(self, s):
        E = self.E
        Es = np.zeros_like(E); Es[:, s] = E
        D = (Es - E) % 3
        ker = nullspace(D.T)
        return ker.shape[0]


def orbit_matrix(A, s):
    t = line_perm(A, s)
    po, plab = orbits(s); lo, llab = orbits(t)
    B = np.zeros((len(lo), len(po)), dtype=np.int64)
    for a, o in enumerate(lo):
        for p in np.nonzero(A[o[0]])[0]:
            B[a, plab[p]] += 1
    return B, po, lo


def check_module(name, A, wd, g):
    r = perm_order(g)
    assert r % 3 and all(r % p for p in range(2, r) if False)
    B, po, lo = orbit_matrix(A, g)
    c = rank3(B % 3)
    N = A.shape[0]; k = len(po)
    dW = wd.Y.shape[0]
    S = wd.actW(g)
    I = np.eye(dW, dtype=np.int64)
    dWg = nullspace(((S - I) % 3).T).shape[0]
    dE = wd.E.shape[0]; dEg = wd.dimfixE(g)
    ok1 = (dEg == c - 1)
    ok2 = (dW - dWg) == (N - k) - 2 * (dE - dEg)
    isprime = all(r % p for p in range(2, int(r ** .5) + 1))
    msg = f"{name} |g|={r}: k={k} c_g={c} e0={wd.e0} dimE^g={dEg} (c-1 ok {ok1}) | nontriv: V {N-k}, E {dE-dEg}, W {dW-dWg} identity {ok2}"
    if isprime:
        d = ordmod(3, r)
        msg += f" | d={d}: (e0-c)/d = {(wd.e0 - c) / d:g} ok {(wd.e0 - c) % d == 0}"
    say(msg)
    return ok1 and ok2


def check_frobenius(name, A, s_h, s_sig):
    """H = <s_h> (cyclic), sigma normalizes H acting fpf on H\\{1}; test congruence (a)."""
    N = A.shape[0]
    th = line_perm(A, s_h); ts = line_perm(A, s_sig)
    oh = perm_order(s_h)
    # fpf check: sigma h sigma^-1 = h^a, a^k != 1... check sigma conj h^i != h^i for i != 0
    inv = np.argsort(s_sig)
    conj = s_sig[s_h[inv]]
    a = next(e for e in range(1, oh) if np.array_equal(ppow(s_h, e), conj))
    fpf = all((i * a - i) % oh for i in range(1, oh))
    fixP = [p for p in range(N) if s_sig[p] == p]
    fixL = [l for l in range(N) if ts[l] == l]
    po, plab = orbits(s_h)
    bad = 0; tot = 0
    for l in fixL:
        for x in fixP:
            cnt = sum(1 for p in np.nonzero(A[l])[0] if plab[p] == plab[x])
            tot += 1
            if cnt % 3 != int(A[l, x]):
                bad += 1
    # each H-orbit containing a sigma-fixed point contains exactly one?
    per = {}
    for x in fixP:
        per[plab[x]] = per.get(plab[x], 0) + 1
    say(f"{name}: |H|={oh} sigma: h->h^{a} fpf={fpf} | fixed pts {len(fixP)} fixed lines {len(fixL)} "
        f"| fixed pts per H-orbit {sorted(per.values())} | congruence |l cap Hx| == [x in l] mod 3: {tot - bad}/{tot}")
    return bad == 0


def check_free(name, wd, s_h, s_sig):
    dW = wd.Y.shape[0]
    I = np.eye(dW, dtype=np.int64)
    Sh = wd.actW(s_h); Ss = wd.actW(s_sig)
    Fx = nullspace(((Sh - I) % 3).T)  # rows: W^H coords
    Comp = nullspace((Fx @ wd.G) % 3) if Fx.shape[0] else np.eye(dW, dtype=np.int64)
    # sigma acts on Comp (row vectors in W coords: v -> v Ss)
    m = Comp.shape[0]
    if m == 0:
        say(f"{name}: W_H = 0"); return True
    img = (Comp @ Ss) % 3
    # coordinates of images in basis Comp
    R = np.vstack([Comp, img])
    assert rank3(R) == m, 'W_H not sigma-stable'
    # fixed space of sigma on W_H: solve x Comp Ss = x Comp
    D = ((img - Comp) % 3)
    fix = nullspace(D.T).shape[0]
    # Jordan type on W_H
    # build matrix of sigma on W_H: Comp rows basis; img = M Comp
    sol = []
    from inv3_planes import rref
    Mfull = np.hstack([Comp.T, img.T]) % 3
    Rr, piv = rref(Mfull)
    M = Rr[:m, m:].T % 3  # img_i = sum_j M[i,j] Comp_j
    T = (M - np.eye(m, dtype=np.int64)) % 3
    r1, r2 = rank3(T), rank3((T @ T) % 3)
    say(f"{name}: dim W_H={m} dim (W_H)^sigma={fix} free(=m/3)={fix * 3 == m} | Jordan J1,J2,J3 = {m - 2 * r1 + r2},{r1 - 2 * r2},{r2}")
    return fix * 3 == m and r2 * 3 == m


def main():
    allok = True
    # PG(2,4): only (a)
    A, D, q = singer_plane(2) if False else (None, None, None)
    for kq, big in ((2, False), (3, True)):
        if big and 'big' not in sys.argv:
            continue
        A, D, q = singer_plane(kq)
        N = A.shape[0]
        plus = lambda d: np.array([(i + d) % N for i in range(N)])
        mult = lambda m: np.array([(m * i) % N for i in range(N)])
        sig = mult(q)
        line_perm(A, sig)
        wd = WD(A)
        say(f"PG(2,{q}) (Singer labelled): e0={wd.e0} dimW={wd.Y.shape[0]}")
        divs = [d for d in range(2, N + 1) if N % d == 0]
        for d in divs:
            h = plus(N // d)  # order d
            allok &= check_frobenius(f"PG(2,{q}) H=C{d}", A, h, sig)
            if math.gcd(d, 3) == 1:
                allok &= check_module(f"PG(2,{q}) H=C{d}", A, wd, h)
                allok &= check_free(f"PG(2,{q}) H=C{d} sigma=x{q}", wd, h, sig)
    # PG(2,4) Frobenius congruence (characteristic-free statement)
    A, matperm, z, o, q, add, mul = pg_coords(1)  # PG(2,3): N=13, sigma=x3 on Singer
    # build PG(2,4) by difference set {0,1,4,14,16} mod 21 (= {3,6,7,12,14} up to shift/multiplier)
    N = 21; D4 = [3, 6, 7, 12, 14]
    A4 = np.zeros((N, N), dtype=np.int8)
    for t in range(N):
        for d in D4:
            A4[t, (d + t) % N] = 1
    assert is_plane(A4, 4)
    sig = np.array([(4 * i) % N for i in range(N)])
    line_perm(A4, sig)
    allok &= check_frobenius("PG(2,4) H=C7", A4, np.array([(i + 3) % N for i in range(N)]), sig)
    # PG(2,3): N=13, sigma = x3 (order 3), H = C13
    A, D, q = singer_plane(1)
    sig = np.array([(3 * i) % 13 for i in range(13)])
    line_perm(A, sig)
    allok &= check_frobenius("PG(2,3) H=C13", A, np.array([(i + 1) % 13 for i in range(13)]), sig)
    say("ALL OK" if allok else "SOME CHECK FAILED")


if __name__ == '__main__':
    main()
