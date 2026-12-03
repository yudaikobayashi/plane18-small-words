"""Frobenius group H:<sigma> (|H| = 49, sigma of order 3, type F1) on a plane of order 18: lift SAT
over the group ring with sigma-equivariance (agents/ternary_W2.md).

Setting: 7 point H-orbits, 7 line H-orbits; sigma fixes orbit 0 on both sides and permutes 1->2->3->1, 4->5->6->4.
Representatives: x_0 = P (sigma-fixed), x_{pi j} = sigma x_j; same for lines.  S_ij = {h : h x_j in l_i}.
Equivariance: S_{pi i, pi j} = alpha(S_ij), alpha = conjugation by sigma (fpf automorphism of order 3).
|S_ij| = K_ij (K fixed, invariant under (pi, pi), K_00 == 1 mod 3).
Plane: for (i,i',g) != (i,i,0): #{(j,a,b): a in S_ij, b in S_i'j, a - b = g} = 1.
usage: tw2_f147.py validate            (PG(2,9) with C13:C3, must be SAT and give a plane)
       tw2_f147.py list                (list the n=18 instances)
       tw2_f147.py run <inst> <timeout> (one n=18 instance, result appended to tw2_f147_done.txt)
"""
import sys, os, itertools, time, json
import numpy as np
from pysat.solvers import Solver
from pysat.card import CardEnc, EncType
import ctypes
try:
    ctypes.windll.kernel32.SetPriorityClass(ctypes.windll.kernel32.GetCurrentProcess(), 0x40)
except Exception:
    pass
HERE = os.path.dirname(os.path.abspath(__file__))
PI = [0, 2, 3, 1, 5, 6, 4]


def build(n, mods, alpha, K, timeout, verbose=True):
    els = list(itertools.product(*[range(q) for q in mods]))
    idx = {g: k for k, g in enumerate(els)}
    h = len(els)
    add = lambda a, b: tuple((x + y) % q for x, y, q in zip(a, b, mods))
    neg = lambda a: tuple((-x) % q for x, q in zip(a, mods))
    al = [idx[alpha(g)] for g in els]
    assert len(set(al)) == h and all(al[al[al[k]]] == k for k in range(h))
    assert all(al[k] != k for k in range(h) if any(els[k]))
    sub = [[idx[add(els[a], neg(els[b]))] for b in range(h)] for a in range(h)]
    N = 7
    # variables: canonical representative of (i,j,g) under (pi,pi,alpha)
    top = [0]
    var = {}
    def V(i, j, g):
        key = (i, j, g)
        if key in var: return var[key]
        # orbit
        orb = [key]
        for _ in range(2):
            a, b, c = orb[-1]
            orb.append((PI[a], PI[b], al[c]))
        top[0] += 1
        for o in orb: var[o] = top[0]
        return top[0]
    for i in range(N):
        for j in range(N):
            for g in range(h): V(i, j, g)
    cl = []
    def card(lits, k, kind='eq'):
        f = {'eq': CardEnc.equals, 'le': CardEnc.atmost}[kind]
        enc = f(lits=lits, bound=k, top_id=top[0], encoding=EncType.seqcounter if k <= 1 else EncType.totalizer)
        top[0] = max(top[0], enc.nv); cl.extend(enc.clauses)
    # cardinalities (orbit reps of (i,j))
    done = set()
    for i in range(N):
        for j in range(N):
            if (i, j) in done: continue
            done |= {(i, j), (PI[i], PI[j]), (PI[PI[i]], PI[PI[j]])}
            if K[i][j] == 0:
                for g in range(h): cl.append([-V(i, j, g)])
            else:
                card([V(i, j, g) for g in range(h)], K[i][j])
    # pair conditions, orbit reps of (i,i') under pi (unordered)
    reps = []
    seen = set()
    for i in range(N):
        for i2 in range(i, N):
            if (i, i2) in seen: continue
            o = [(i, i2)]
            for _ in range(2):
                a, b = o[-1]; o.append((PI[a], PI[b]))
            for a, b in o: seen.add((a, b)); seen.add((b, a))
            reps.append((i, i2))
    nz = 0
    for (i, i2) in reps:
        buckets = [[] for _ in range(h)]
        for j in range(N):
            if K[i][j] == 0 or K[i2][j] == 0: continue
            for a in range(h):
                for b in range(h):
                    if i == i2 and a >= b: continue
                    x, y = V(i, j, a), V(i2, j, b)
                    top[0] += 1; z = top[0]; nz += 1
                    cl.extend([[-z, x], [-z, y], [z, -x, -y]])
                    buckets[sub[a][b]].append(z)
                    if i == i2: buckets[sub[b][a]].append(z)
        for g in range(h):
            if i == i2 and g == 0: continue
            card(buckets[g], 1)
    # symmetry breaking: translation of the representatives of the cycled orbits
    zero = idx[tuple([0] * len(mods))]
    for c in (1, 4):
        if K[0][c] > 0: cl.append([V(0, c, zero)])          # column shift of point cycle c
        if K[c][0] > 0: cl.append([V(c, 0, zero)])          # row shift of line cycle c
    if verbose:
        print(f"vars {top[0]} (base {len(set(var.values()))}, z {nz}) clauses {len(cl)}", flush=True)
    t0 = time.time()
    with Solver(name='cadical153', bootstrap_with=cl) as s:
        import threading
        timer = threading.Timer(timeout, lambda: s.interrupt())
        timer.start()
        res = s.solve_limited(expect_interrupt=True)
        timer.cancel()
        model = s.get_model() if res else None
    dt = time.time() - t0
    S = None
    if model is not None:
        ms = set(l for l in model if l > 0)
        S = [[[g for g in range(h) if V(i, j, g) in ms] for j in range(N)] for i in range(N)]
    return res, dt, S, els


def to_plane(S, els, mods, n):
    h = len(els); idx = {g: k for k, g in enumerate(els)}
    add = lambda a, b: tuple((x + y) % q for x, y, q in zip(a, b, mods))
    N = 7 * h
    A = np.zeros((N, N), dtype=np.int64)
    for i in range(7):
        for t in range(h):
            for j in range(7):
                for a in S[i][j]:
                    A[i * h + t, j * h + idx[add(els[t], els[a])]] = 1
    return A


def validate():
    # PG(2,9) Singer labelled, H = C13 = <+7>, sigma = x9
    sys.argv = ['x']
    import tw2_verify as T
    A, D, q = T.singer_plane(2)
    N = 91
    # point orbit of residue r mod 7, ordered by pi: 0 | 1,2,4 | 3,6,5   (sigma: r -> 2r mod 7)
    order = [0, 1, 2, 4, 3, 6, 5]
    # reps: x_r = r (sigma(r) = 9r = 2r mod 7 and 9r is the rep of 2r? use x_{pi j} = sigma x_j)
    preps = [0, 1, 9, 81 % 91, 3, 27, 243 % 91]
    # lines: line t = D + t; sigma maps line t to line 9t + s0 where 9D = D + s0
    nineD = sorted((9 * d) % N for d in D)
    s0 = next(s for s in range(N) if sorted((d + s) % N for d in D) == nineD)
    sl = lambda t: (9 * t + s0) % N
    fixl = next(t for t in range(N) if sl(t) == t)
    # line H-orbits: t mod 7; sigma maps orbit of t to orbit of sl(t)
    orbs = {}
    lreps = [fixl]
    rest = [r for r in range(7) if r != fixl % 7]
    t1 = next(t for t in range(N) if t % 7 in rest)
    c1 = [t1, sl(t1), sl(sl(t1))]
    t2 = next(t for t in range(N) if t % 7 not in [x % 7 for x in c1] + [fixl % 7])
    c2 = [t2, sl(t2), sl(sl(t2))]
    lreps += c1 + c2
    assert len(set(x % 7 for x in lreps)) == 7
    # S_ij = {g in Z13 : x_j + 7g in line l_i}
    Lset = [set((d + t) % N for d in D) for t in range(N)]
    S = [[sorted(g for g in range(13) if (preps[j] + 7 * g) % N in Lset[lreps[i]]) for j in range(7)] for i in range(7)]
    K = [[len(S[i][j]) for j in range(7)] for i in range(7)]
    print('K (PG(2,9), C13):', K)
    # equivariance check of the true S
    for i in range(7):
        for j in range(7):
            assert sorted((9 * g) % 13 for g in S[i][j]) == S[PI[i]][PI[j]], (i, j)
    print('true S is equivariant: OK')
    res, dt, Ssol, els = build(9, [13], lambda g: ((9 * g[0]) % 13,), K, 600)
    print('SAT' if res else res, f'{dt:.1f}s')
    if res:
        A2 = to_plane(Ssol, els, [13], 9)
        G = A2 @ A2.T
        print('solution is a plane of order 9:', np.array_equal(G, 9 * np.eye(91, dtype=np.int64) + 1))


def instances():
    Ks = [l for l in open(os.path.join(HERE, '..', 'grp', 'k49c.txt')).read().split()]
    perms = []  # permutations of cycle type 1+3+3 as arrays p (p[i] = image)
    for fix in range(7):
        rest = [i for i in range(7) if i != fix]
        for a in itertools.combinations(rest, 3):
            if rest[0] not in a: continue
            b = [i for i in rest if i not in a]
            for ca in [(a[0], a[1], a[2]), (a[0], a[2], a[1])]:
                for cb in [tuple(b), (b[0], b[2], b[1])]:
                    p = list(range(7))
                    for c in (ca, cb):
                        p[c[0]] = c[1]; p[c[1]] = c[2]; p[c[2]] = c[0]
                    perms.append(p)
    def std(p):
        fix = next(i for i in range(7) if p[i] == i)
        a = next(i for i in range(7) if i != fix)
        b = next(i for i in range(7) if i not in (fix, a, p[a], p[p[a]]))
        return [fix, a, p[a], p[p[a]], b, p[b], p[p[b]]]
    cents = []
    for ra in range(3):
        for rb in range(3):
            for sw in (0, 1):
                A_ = [1, 2, 3][ra:] + [1, 2, 3][:ra]; B_ = [4, 5, 6][rb:] + [4, 5, 6][:rb]
                if sw: A_, B_ = B_, A_
                cents.append([0] + A_ + B_)
    out = []; seen = set()
    for ci, l in enumerate(Ks):
        K0 = np.array([[int(c) for c in r] for r in l.split(',')])
        for tr in (0, 1):
            K = K0.T if tr else K0
            for pr in perms:
                for pc in perms:
                    if not np.array_equal(K[np.ix_(pr, pc)], K): continue
                    Kp = K[np.ix_(std(pr), std(pc))]
                    if Kp[0, 0] % 3 != 1: continue
                    assert np.array_equal(Kp[np.ix_(PI, PI)], Kp)
                    if Kp.tobytes() in seen: continue
                    for cr in cents:
                        for cc in cents:
                            seen.add(Kp[np.ix_(cr, cc)].tobytes())
                    out.append((ci, tr, Kp.tolist()))
    return out


GROUPS = {
    'C49': ([49], lambda g: ((18 * g[0]) % 49,)),
    'C7xC7s': ([7, 7], lambda g: ((2 * g[0]) % 7, (2 * g[1]) % 7)),
    'C7xC7d': ([7, 7], lambda g: ((2 * g[0]) % 7, (4 * g[1]) % 7)),
}


def main():
    if sys.argv[1] == 'validate':
        validate(); return
    inst = instances()
    jobs = [(gname, k) for gname in GROUPS for k in range(len(inst))]
    if sys.argv[1] == 'list':
        print(len(inst), 'K-instances;', len(jobs), 'jobs')
        for k, (ci, tr, Kp) in enumerate(inst):
            print(k, 'class', ci, 'T' if tr else '', Kp)
        return
    if sys.argv[1] == 'run':
        jid = int(sys.argv[2]); T = float(sys.argv[3])
        gname, k = jobs[jid]
        ci, tr, Kp = inst[k]
        mods, alpha = GROUPS[gname]
        res, dt, S, els = build(18, mods, alpha, Kp, T)
        line = json.dumps({'job': jid, 'group': gname, 'k': k, 'class': ci, 'T': tr, 'res': res, 'sec': round(dt, 1)})
        if res:
            A2 = to_plane(S, els, mods, 18)
            ok = np.array_equal(A2 @ A2.T, 18 * np.eye(343, dtype=np.int64) + 1)
            line = line[:-1] + f', "plane_ok": {str(ok).lower()}, "S": {json.dumps(S)}' + '}'
        with open(os.path.join(HERE, 'tw2_f147_done.txt'), 'a') as f:
            f.write(line + '\n')
        print(line[:300])


if __name__ == '__main__':
    main()
