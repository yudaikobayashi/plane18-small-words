"""C7-quotient M of a plane of order n with semiregular H (agents/order49_rank.md), SAT version.
Thermometer encoding l[i][j][c][v] = [x_ijc >= v]; x*x' = #{(v,v') : l_v and l'_v'}, so every Gram equation
(M M^* = n I + t (sum Q) J, and the same for M^* M) is a cardinality constraint over AND literals.
usage: python o49_qsat.py k49 <idx> <timeout_s> [extra]   (extra: r0 = force all blocks const mod 3 (must be UNSAT))
       python o49_qsat.py test
"""
import sys, os, time, json, threading
from pysat.solvers import Solver
from pysat.card import CardEnc, EncType
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)


def build(K, n, m, t, maxv=None):
    k = len(K)
    top = [0]
    def nv():
        top[0] += 1; return top[0]
    cl = []
    def card(lits, b, kind):
        f = {'eq': CardEnc.equals, 'le': CardEnc.atmost, 'ge': CardEnc.atleast}[kind]
        if kind == 'eq' and b == 0:
            cl.extend([[-l] for l in lits]); return
        e = f(lits=lits, bound=b, top_id=top[0], encoding=EncType.totalizer if len(lits) > 6 else EncType.seqcounter)
        top[0] = max(top[0], e.nv); cl.extend(e.clauses)
    cap = lambda i, j: min(t, K[i][j], maxv if maxv else 99)
    L = [[[[nv() for v in range(cap(i, j))] for c in range(m)] for j in range(k)] for i in range(k)]
    for i in range(k):
        for j in range(k):
            for c in range(m):
                for v in range(1, cap(i, j)):
                    cl.append([-L[i][j][c][v], L[i][j][c][v - 1]])
            card([l for c in range(m) for l in L[i][j][c]], K[i][j], 'eq')
    andc = {}
    def AND(a, b):
        if a == b: return a
        key = (min(a, b), max(a, b))
        if key not in andc:
            z = nv(); cl.extend([[-z, a], [-z, b], [z, -a, -b]]); andc[key] = z
        return andc[key]
    def prodlits(c1, c2):
        return [AND(a, b) for a in c1 for b in c2]
    for i in range(k):
        for i2 in range(i, k):
            for d in range(m):
                if i == i2 and d > m - d: continue
                lits = []
                for j in range(k):
                    for c in range(m):
                        lits += prodlits(L[i][j][c], L[i2][j][(c + d) % m])
                rhs = (n if (i == i2 and d == 0) else 0) + t
                if i == i2 and d == 0:
                    pass
                elif i == i2 and 2 * d == m:
                    pass
                elif i == i2:
                    # each unordered product counted once per c; fine (sum over c of x_c x_{c+d}) -- d and m-d equal sums
                    pass
                card(lits, rhs, 'eq')
    for j in range(k):
        for j2 in range(j, k):
            for d in range(m):
                if j == j2 and d > m - d: continue
                lits = []
                for i in range(k):
                    for c in range(m):
                        lits += prodlits(L[i][j][c], L[i][j2][(c + d) % m])
                card(lits, (n if (j == j2 and d == 0) else 0) + t, 'eq')
    # normal form: x[0][j][0] >= x[0][j][c]; x[i][0][0] >= x[i][0][c]   (level-wise: l_v(c) -> l_v(0))
    for j in range(k):
        for c in range(1, m):
            for v in range(cap(0, j)):
                cl.append([-L[0][j][c][v], L[0][j][0][v]])
    for i in range(1, k):
        for c in range(1, m):
            for v in range(cap(i, 0)):
                cl.append([-L[i][0][c][v], L[i][0][0][v]])
    return cl, L, top[0]


def run(cl, L, T, K, m):
    s = Solver(name='cadical153', bootstrap_with=cl)
    timer = threading.Timer(T, lambda: s.interrupt()); timer.start()
    t0 = time.time()
    r = s.solve_limited(expect_interrupt=True)
    timer.cancel()
    dt = time.time() - t0
    sol = None
    if r:
        mdl = set(l for l in s.get_model() if l > 0)
        k = len(K)
        sol = [[[sum(1 for l in L[i][j][c] if l in mdl) for c in range(m)] for j in range(k)] for i in range(k)]
    s.delete()
    return {True: 'SAT', False: 'UNSAT', None: 'UNKNOWN'}[r], dt, sol


def test():
    import o49_quot as o
    out = []
    for (q, p, e, h, tt) in [(4, 2, 2, 7, 1), (9, 3, 2, 13, 1), (9, 3, 2, 7, 1), (16, 2, 4, 39, 13), (16, 2, 4, 21, 7),
                             (16, 2, 4, 21, 3), (16, 2, 4, 91, 13), (16, 2, 4, 13, 1)]:
        D, N = o.singer_D(q, p, e)
        K, Mreal = o.plane_quotients(D, N, h, tt)
        m = h // tt
        cl, L, nvars = build(K, q, m, tt)
        st, dt, sol = run(cl, L, 300, K, m)
        ok = o.check_sol(sol, K, q, m, tt) if sol else None
        msg = f'[qsat] PG(2,{q}) H=C{h} T=C{tt} k={N//h} Q=C{m}: vars {nvars} clauses {len(cl)}: {st} {dt:.1f}s valid={ok}'
        print(msg, flush=True); out.append(msg)
    return out


if __name__ == '__main__':
    if sys.argv[1] == 'test':
        out = test()
        open(os.path.join(HERE, 'o49_quot_test.log'), 'a').write('\n'.join(out) + '\n')
    else:
        idx = int(sys.argv[2]); T = float(sys.argv[3]); extra = sys.argv[4] if len(sys.argv) > 4 else ''
        lines = open(os.path.join(HERE, '..', 'grp', 'k49c.txt')).read().split('\n')
        K = [[int(c) for c in r] for r in lines[idx].split(',')]
        cl, L, nvars = build(K, 18, 7, 7, maxv=3)
        if extra == 'r0':
            # every block constant mod 3: x_c - x_0 == 0 mod 3, values 0..3 -> x_c == x_0 or {x_0,x_c} = {0,3}
            for i in range(7):
                for j in range(7):
                    lv = L[i][j]
                    for c in range(1, 7):
                        # levels: equal level-1 indicator unless (0,3); simple: x in {0,3} pattern only when K allows
                        # encode: x_c >= 1 and x_c <= 2  ->  x_0 == x_c ; i.e. [l1 & !l3](c) -> l1(0)==l1(c), l2(0)==l2(c), l3(0)==l3(c)
                        pass
            # simpler sufficient encoding of "const mod 3" with values 0..3: forbid any two positions with residues differing
            def res_lits(i, j, c):
                lv = L[i][j][c]; n_ = len(lv)
                return lv, n_
            import itertools
            for i in range(7):
                for j in range(7):
                    n_ = len(L[i][j][0])
                    vals = range(n_ + 1)
                    for c1 in range(7):
                        for c2 in range(c1 + 1, 7):
                            for a in vals:
                                for b in vals:
                                    if (a - b) % 3 == 0: continue
                                    # forbid x_c1 == a and x_c2 == b
                                    def eqlits(c, val):
                                        lv = L[i][j][c]; r = []
                                        if val > 0: r.append(-lv[val - 1])
                                        if val < len(lv): r.append(lv[val])
                                        return r
                                    cl.append(eqlits(c1, a) + eqlits(c2, b))
        print('vars', nvars, 'clauses', len(cl), flush=True)
        st, dt, sol = run(cl, L, T, K, 7)
        print(idx, extra, st, f'{dt:.1f}', flush=True)
        if sol:
            import o49_quot as o
            assert o.check_sol(sol, K, 18, 7, 7)
            json.dump({'K': K, 'M': sol}, open(os.path.join(HERE, f'o49_quot_sol{idx}.json'), 'w'))
