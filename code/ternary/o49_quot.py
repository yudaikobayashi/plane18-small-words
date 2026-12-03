"""Intermediate quotient of an orbit matrix (agents/order49_rank.md).

Setting: a plane of order n with a semiregular collineation group H (k point orbits, k line orbits),
a subgroup T <= H with cyclic quotient Q = H/T of order m.  K (k x k) is the H-orbit matrix.
The T-orbit matrix B_T, with its Q-action, is a k x k matrix M over Z[Q]:
    M_ij = sum_c x[i][j][c] g^c,   x >= 0,   sum_c x[i][j][c] = K_ij,   x <= t = |T|,
    M M^* = n I + t (sum Q) J      and      M^* M = n I + t (sum Q) J.
This script searches for such M with CP-SAT (K fixed).

usage:
  python o49_quot.py test                       # known planes (feasible) + order 10 / C37 (infeasible)
  python o49_quot.py k49 <idx> <T> [workers]    # order 18, K = line idx of grp/k49c.txt, Q = C7, t = 7
"""
import sys, os, time, itertools, json
import numpy as np
from ortools.sat.python import cp_model

HERE = os.path.dirname(os.path.abspath(__file__))


def build(K, n, m, t, extra=None):
    k = len(K)
    md = cp_model.CpModel()
    x = [[[md.NewIntVar(0, min(t, K[i][j]), f'x{i}_{j}_{c}') for c in range(m)] for j in range(k)] for i in range(k)]
    for i in range(k):
        for j in range(k):
            md.Add(sum(x[i][j]) == K[i][j])
    prod = {}

    def P(a, b):
        key = (a, b) if a <= b else (b, a)
        if key in prod:
            return prod[key]
        (i, j, c), (i2, j2, c2) = key
        if K[i][j] == 0 or K[i2][j2] == 0:
            prod[key] = 0
            return 0
        if key[0] == key[1]:
            v = md.NewIntVar(0, min(t, K[i][j]) ** 2, '')
            md.AddMultiplicationEquality(v, [x[i][j][c], x[i][j][c]])
        else:
            v = md.NewIntVar(0, min(t, K[i][j]) * min(t, K[i2][j2]), '')
            md.AddMultiplicationEquality(v, [x[i][j][c], x[i2][j2][c2]])
        prod[key] = v
        return v
    # rows: sum_j sum_c x[i][j][c] x[i2][j][c+d] = n[i=i2,d=0] + t
    for i in range(k):
        for i2 in range(i, k):
            for d in range(m):
                if i == i2 and d > m - d:
                    continue
                terms = [P((i, j, c), (i2, j, (c + d) % m)) for j in range(k) for c in range(m)]
                md.Add(sum(terms) == (n if (i == i2 and d == 0) else 0) + t)
    for j in range(k):
        for j2 in range(j, k):
            for d in range(m):
                if j == j2 and d > m - d:
                    continue
                terms = [P((i, j, c), (i, j2, (c + d) % m)) for i in range(k) for c in range(m)]
                md.Add(sum(terms) == (n if (j == j2 and d == 0) else 0) + t)
    # normal form: column shifts make x[0][j][0] maximal in its block; row shifts (i>=1) make x[i][0][0] maximal
    for j in range(k):
        for c in range(1, m):
            md.Add(x[0][j][0] >= x[0][j][c])
    for i in range(1, k):
        for c in range(1, m):
            md.Add(x[i][0][0] >= x[i][0][c])
    if extra:
        extra(md, x)
    return md, x


def solve(K, n, m, t, T, workers=6, extra=None, log=False):
    md, x = build(K, n, m, t, extra)
    s = cp_model.CpSolver()
    s.parameters.max_time_in_seconds = T
    s.parameters.num_workers = workers
    s.parameters.log_search_progress = log
    t0 = time.time()
    st = s.Solve(md)
    dt = time.time() - t0
    sol = None
    if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        k = len(K)
        sol = [[[s.Value(x[i][j][c]) for c in range(m)] for j in range(k)] for i in range(k)]
    return s.StatusName(st), dt, sol


def check_sol(sol, K, n, m, t):
    k = len(K)
    X = np.array(sol)
    for i in range(k):
        for i2 in range(k):
            for d in range(m):
                v = sum(X[i, j, c] * X[i2, j, (c + d) % m] for j in range(k) for c in range(m))
                if v != (n if (i == i2 and d == 0) else 0) + t:
                    return False
    for j in range(k):
        for j2 in range(k):
            for d in range(m):
                v = sum(X[i, j, c] * X[i, j2, (c + d) % m] for i in range(k) for c in range(m))
                if v != (n if (j == j2 and d == 0) else 0) + t:
                    return False
    return bool((X.sum(axis=2) == np.array(K)).all())


# ---------- known planes: Singer difference sets ----------
def gf_poly_field(p, e):
    """GF(p^e) as int-encoded polys; returns (mul, add, elements) with a primitive element search."""
    import random
    q = p ** e

    def enc(v):
        return sum(int(c) * p ** i for i, c in enumerate(v))

    def dec(a):
        return [(a // p ** i) % p for i in range(e)]
    # find irreducible monic poly f of degree e with x primitive
    for tail in itertools.product(range(p), repeat=e):
        f = list(tail) + [1]
        if f[0] == 0:
            continue
        def mulx(v):
            r = [0] + v[:-1]
            top = v[-1]
            return [(r[i] - top * f[i]) % p for i in range(e)]
        v = [1] + [0] * (e - 1); o = 0
        seen_one = False
        for o in range(1, q):
            v = mulx(v)
            if v == [1] + [0] * (e - 1):
                break
        if o == q - 1:
            return f, mulx
    raise RuntimeError


def singer_D(q, p, e):
    """Singer difference set in Z_N, N = q^2+q+1, q = p^e, via GF(q^3) = GF(p^{3e})."""
    E = 3 * e
    f, mulx = gf_poly_field(p, E)
    Q3 = p ** E
    N = q * q + q + 1
    # powers alpha^i as coefficient vectors; trace to GF(q) zero  <=>  alpha^i in a fixed 2-dim GF(q) subspace.
    # Use: x in ker Tr  <=>  Tr(x)=0, Tr(x)=x+x^q+x^{q^2}; compute via exponent table.
    pw = []
    v = [1] + [0] * (E - 1)
    for i in range(Q3 - 1):
        pw.append(tuple(v)); v = mulx(v)
    idx = {w: i for i, w in enumerate(pw)}

    def addv(a, b):
        return tuple((x + y) % p for x, y in zip(a, b))
    D = set()
    for i in range(Q3 - 1):
        s = addv(addv(pw[i], pw[(i * q) % (Q3 - 1)]), pw[(i * q * q) % (Q3 - 1)])
        if not any(s):
            D.add(i % N)
    D = sorted(D)
    assert len(D) == q + 1
    diffs = sorted((a - b) % N for a in D for b in D if a != b)
    assert diffs == list(range(1, N)), 'not a difference set'
    return D, N


def plane_quotients(D, N, h, tt):
    """H = subgroup of order h of Z_N, T <= H of order tt. Returns K (k x k) and M (k x k x m)."""
    k = N // h; m = h // tt
    # points x: H-orbit = x mod k; within an H-orbit, H/T coordinate: H = k*Z_N/..., x = j + k*u, u in Z_h, coset of T = u mod m
    K = [[0] * k for _ in range(k)]
    M = [[[0] * m for _ in range(m)] for _ in range(k)]
    M = [[[0] * m for _ in range(k)] for _ in range(k)]
    for i in range(k):           # line i = D + i
        for d in D:
            x = (d + i) % N
            j = x % k; u = ((x - j) // k) % h
            K[i][j] += 1
            M[i][j][u % m] += 1
    return K, M


def test():
    out = []
    cases = [  # (q, p, e, h, t)
        (4, 2, 2, 7, 1), (4, 2, 2, 3, 1), (9, 3, 2, 13, 1), (9, 3, 2, 7, 1),
        (16, 2, 4, 39, 13), (16, 2, 4, 21, 7), (16, 2, 4, 21, 3), (16, 2, 4, 91, 13), (16, 2, 4, 13, 1),
        (27, 3, 3, 1, 1)]
    for (q, p, e, h, tt) in cases:
        if h == 1:
            continue
        D, N = singer_D(q, p, e)
        K, Mreal = plane_quotients(D, N, h, tt)
        m = h // tt
        ok_real = check_sol(Mreal, K, q, m, tt)
        st, dt, sol = solve(K, q, m, tt, 300, 6)
        ok = check_sol(sol, K, q, m, tt) if sol else None
        msg = f'PG(2,{q}) H=C{h} T=C{tt} k={N//h} Q=C{m}: real M satisfies model={ok_real}; solver {st} {dt:.1f}s, sol valid={ok}'
        print(msg, flush=True); out.append(msg)
    # negative: order 10 with C37 (k=3), all K
    n = 10; k = 3; h = 37
    Ks = enum_K(n, k, h)
    msg = f'order 10, H=C37 (T=1): {len(Ks)} orbit matrices K'
    print(msg, flush=True); out.append(msg)
    for K in Ks:
        st, dt, sol = solve(K, n, 37, 1, 300, 6)
        msg = f'  K={K}: {st} {dt:.1f}s'
        print(msg, flush=True); out.append(msg)
    return out


def enum_K(n, k, h):
    """all k x k K with K K^T = K^T K = n I + h J up to row/col perms (crude: sorted rows, dedupe)."""
    rows = [r for r in itertools.product(range(n + 2), repeat=k) if sum(r) == n + 1 and sum(v * v for v in r) == n + h]
    res = set()
    for R in itertools.combinations_with_replacement(rows, k):
        A = np.array(R)
        if (A @ A.T == n * np.eye(k, dtype=int) + h).all() and (A.T @ A == n * np.eye(k, dtype=int) + h).all():
            # canonical up to row & col perms (k small)
            best = min(tuple(map(tuple, sorted(map(tuple, A[:, list(pc)].tolist())))) for pc in itertools.permutations(range(k)))
            res.add(best)
    return [list(map(list, r)) for r in sorted(res)]


if __name__ == '__main__':
    if sys.argv[1] == 'test':
        out = test()
        with open(os.path.join(HERE, 'o49_quot_test.log'), 'a') as f:
            f.write('\n'.join(out) + '\n')
    elif sys.argv[1] == 'k49':
        idx = int(sys.argv[2]); T = float(sys.argv[3]); w = int(sys.argv[4]) if len(sys.argv) > 4 else 6
        lines = open(os.path.join(HERE, '..', 'grp', 'k49c.txt')).read().split('\n')
        K = [[int(c) for c in r] for r in lines[idx].split(',')]
        st, dt, sol = solve(K, 18, 7, 7, T, w)
        print(idx, st, f'{dt:.1f}', flush=True)
        if sol:
            assert check_sol(sol, K, 18, 7, 7)
            with open(os.path.join(HERE, f'o49_quot_sol{idx}.json'), 'w') as f:
                json.dump({'K': K, 'M': sol}, f)
