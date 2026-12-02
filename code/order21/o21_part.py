# "Partition model" for an even 28-set S with Stab >= G = <tau,sigma> = Z7:Z3 (order21_rest.md, section B).
# Blocks = S-lines (28 four-lines + 210 two-lines, as subsets of S).  Every non-S point z gives a partition part(z)
# of S into blocks (the S-lines through z).  Two lines meet in exactly one point, hence:
#   blocks meeting in S  -> no common non-S point;   blocks disjoint in S -> exactly one common non-S point.
# So: the 315 partitions part(z) must contain every S-disjoint block pair exactly once (and no other condition is used).
# G acts on S; non-S points are given as orbit representatives r with stabilizer H_r (part(r) is H_r-invariant)
# and forced incidences with H_r-fixed blocks.  SAT (CaDiCaL), exact; UNSAT = the configuration is impossible.
# usage:  o21_part.py validate q        (PG(2,q) hyperoval, q in {4,8}: must be SAT, with trivial group and a group)
#         o21_part.py CASE [params]     (see build() below)
import sys, itertools, time
from pysat.solvers import Cadical153
from pysat.card import CardEnc, EncType
from pysat.formula import IDPool

def compose(g, h):  # (g o h)(x) = g(h(x)), perms as tuples on S indices
    return tuple(g[h[x]] for x in range(len(h)))

def inverse(g):
    r = [0] * len(g)
    for x, y in enumerate(g): r[y] = x
    return tuple(r)

REDUNDANT = 0  # set to n+1 to add the implied block-degree constraints (R1)
def solve(nS, blocks, G, reps, verbose=True, limit_s=None, symbreak=True, redundant=None, PF=None, amo_only=False):
    if redundant is None: redundant = REDUNDANT
    """nS: number of S points; blocks: list of frozensets of S indices; G: list of perms (tuples), G[0] = identity;
    reps: list of (H, forced) with H = list of indices into G (stabilizer), forced = {block index: 0/1}."""
    bidx = {B: i for i, B in enumerate(blocks)}
    nb = len(blocks)
    img = [[bidx[frozenset(g[x] for x in B)] for B in blocks] for g in G]
    Ginv = [G.index(inverse(g)) for g in G]
    # disjoint pairs and their G-orbits
    disj = [(i, j) for i in range(nb) for j in range(i + 1, nb) if not (blocks[i] & blocks[j])]
    seen = set(); orbreps = []
    for (i, j) in disj:
        if (i, j) in seen: continue
        orbreps.append((i, j))
        for gi in range(len(G)):
            a, b = img[gi][i], img[gi][j]; seen.add((min(a, b), max(a, b)))
    pool = IDPool(); cl = []
    y = lambda r, B: pool.id(('y', r, B))
    through = [[B for B in range(nb) if x in blocks[B]] for x in range(nS)]
    cosets = []
    for r, (H, forced) in enumerate(reps):
        for h in H:
            for B in range(nb):
                if img[h][B] != B: cl += [[-y(r, B), y(r, img[h][B])]]
        for B, v in forced.items(): cl.append([y(r, B)] if v else [-y(r, B)])
        for x in range(nS):
            enc = CardEnc.equals([y(r, B) for B in through[x]], 1, vpool=pool, encoding=EncType.pairwise)
            cl += enc.clauses
        Hs = [G[h] for h in H]; cs = []; got = set()
        for gi, g in enumerate(G):
            key = frozenset(compose(g, h) for h in Hs)
            if key not in got: got.add(key); cs.append(gi)
        cosets.append(cs)
    tot = sum(len(cs) for cs in cosets)
    andv = {}
    def AND(r, a, b):
        a, b = min(a, b), max(a, b)
        if (r, a, b) not in andv:
            v = pool.id(('and', r, a, b)); andv[r, a, b] = v
            cl.extend([[-v, y(r, a)], [-v, y(r, b)], [v, -y(r, a), -y(r, b)]])
        return andv[r, a, b]
    for (i, j) in orbreps:
        if PF is not None and not PF((i, j)): continue
        lits = []
        for r in range(len(reps)):
            for gi in cosets[r]:
                gv = Ginv[gi]; lits.append(AND(r, img[gv][i], img[gv][j]))
        cnt = {}
        for l in lits: cnt[l] = cnt.get(l, 0) + 1
        for l, c in cnt.items():
            if c > 1: cl.append([-l])
        u = list(cnt)
        if not amo_only: cl.append(u)
        cl += CardEnc.atmost(u, 1, vpool=pool, encoding=EncType.seqcounter).clauses
    # symmetry breaking (valid: only selects representatives / orders orbits):
    #  rep with trivial stabilizer = lex-min partition vector in its G-orbit; reps with equal (H, forced) ordered by lex.
    def lexle(a, b, strict=False):
        e = pool.id(('lex', len(cl), 0)); cl.append([e])
        for i in range(len(a)):
            cl.append([-e, -a[i], b[i]])
            e2 = pool.id(('lex', len(cl), i + 1))
            cl.append([-e, a[i], b[i], e2]); cl.append([-e, -a[i], -b[i], e2])
            e = e2
        if strict: cl.append([-e])
    if symbreak:
        for r, (H, forced) in enumerate(reps):
            if len(H) == 1:
                for gi in range(1, len(G)):
                    gv = Ginv[gi]
                    lexle([y(r, B) for B in range(nb)], [y(r, img[gv][B]) for B in range(nb)])
        for r in range(len(reps)):
            for r2 in range(r + 1, len(reps)):
                if reps[r][0] == reps[r2][0] and reps[r][1] == reps[r2][1]:
                    if any(reps[r3][0] == reps[r][0] and reps[r3][1] == reps[r][1] for r3 in range(r + 1, r2)): continue
                    lexle([y(r, B) for B in range(nb)], [y(r2, B) for B in range(nb)], strict=True)
    if redundant:
        # (R1) block B lies in exactly 19-|B| of the partitions (implied; added for propagation)
        bseen = set()
        for B in range(nb):
            if B in bseen: continue
            for gi in range(len(G)): bseen.add(img[gi][B])
            lits = [y(r, img[Ginv[gi]][B]) for r in range(len(reps)) for gi in cosets[r]]
            cl += CardEnc.equals(lits, redundant - len(blocks[B]), vpool=pool, encoding=EncType.totalizer).clauses
    if verbose:
        print(f'  blocks {nb}, disjoint pairs {len(disj)} in {len(orbreps)} G-orbits, non-S points {tot}, vars {pool.top}, clauses {len(cl)}', flush=True)
    s = Cadical153(bootstrap_with=cl)
    t0 = time.time(); ok = s.solve(); dt = time.time() - t0
    res = None
    if ok:
        mdl = set(l for l in s.get_model() if l > 0)
        res = [[B for B in range(nb) if y(r, B) in mdl] for r in range(len(reps))]
        # independent check: expand all partitions, verify every disjoint pair exactly once, meeting pairs never
        parts = [frozenset(img[gi][B] for B in res[r]) for r in range(len(reps)) for gi in cosets[r]]
        for P in parts:
            cov = sorted(x for B in P for x in blocks[B]); assert cov == list(range(nS))
        cnt = {}
        for P in parts:
            for a, b in itertools.combinations(sorted(P), 2): cnt[a, b] = cnt.get((a, b), 0) + 1
        if PF is None and not amo_only: assert all(cnt.get(p, 0) == 1 for p in disj) and len(cnt) == len(disj)
    s.delete()
    return ok, dt, res

# ---------------- validation on PG(2,q) hyperovals ----------------
def gf(q):
    if q == 4: poly, m = 0b111, 2
    else: poly, m = 0b1011, 3
    def mul(a, b):
        r = 0
        while b:
            if b & 1: r ^= a
            b >>= 1; a <<= 1
            if a >> m: a ^= poly
        return r
    return mul

def validate(q):
    mul = gf(q)
    pts = []
    for v in itertools.product(range(q), repeat=3):
        if v == (0, 0, 0): continue
        f = [x for x in v if x][0]
        inv = [b for b in range(1, q) if mul(f, b) == 1][0]
        w = tuple(mul(inv, x) for x in v)
        if w not in pts: pts.append(w)
    dot = lambda p, l: mul(p[0], l[0]) ^ mul(p[1], l[1]) ^ mul(p[2], l[2])
    lines = [frozenset(i for i, p in enumerate(pts) if dot(p, l) == 0) for l in pts]
    O = [pts.index((1, t, mul(t, t))) for t in range(q)] + [pts.index((0, 0, 1)), pts.index((0, 1, 0))]
    Sset = {p: k for k, p in enumerate(O)}
    blocks = sorted(set(frozenset(Sset[p] for p in L if p in Sset) for L in lines if len(L & set(O)) > 0), key=sorted)
    assert all(len(B) == 2 for B in blocks)
    nonS = [i for i in range(len(pts)) if i not in Sset]
    def run(group_mats, name):
        # group elements as point permutations (matrix acting on column vectors), restricted to S
        def act(M, p):
            v = [mul(M[r][0], p[0]) ^ mul(M[r][1], p[1]) ^ mul(M[r][2], p[2]) for r in range(3)]
            f = [x for x in v if x][0]; inv = [b for b in range(1, q) if mul(f, b) == 1][0]
            return pts.index(tuple(mul(inv, x) for x in v))
        perms_full = [tuple(act(M, p) for p in pts) for M in group_mats]
        G = [tuple(Sset[pf[O[k]]] for k in range(len(O))) for pf in perms_full]
        ident = tuple(range(len(O))); assert G[0] == ident
        done = set(); reps = []
        for z in nonS:
            if z in done: continue
            orb = set(pf[z] for pf in perms_full); done |= orb
            H = [gi for gi, pf in enumerate(perms_full) if pf[z] == z]
            bl = {B: i for i, B in enumerate(blocks)}
            forced = {}
            for i, B in enumerate(blocks):
                if all(bl[frozenset(G[h][x] for x in B)] == i for h in H) and len(H) > 1:
                    L = [L for L in lines if frozenset(Sset[p] for p in L if p in Sset) == B][0]
                    forced[i] = 1 if z in L else 0
            reps.append((H, forced))
        ok, dt, _ = solve(len(O), blocks, G, reps)
        print(f'validate PG(2,{q}) hyperoval, group {name} (order {len(G)}), reps {len(reps)}: {"SAT" if ok else "UNSAT"} {dt:.1f}s', flush=True)
    I3 = ((1, 0, 0), (0, 1, 0), (0, 0, 1))
    if q == 4: run([I3], 'trivial')
    # t -> a t : diag(1, a, a^2);  t -> t + b : [[1,0,0],[b,1,0],[b^2,0,1]]  (both preserve the conic + nucleus)
    Gm = [((1, 0, 0), (0, a, 0), (0, 0, mul(a, a))) for a in range(1, q)]
    run(Gm, 'multiplicative Z_{q-1}')
    Ga = []
    for a in range(1, q):
        for b in range(q):
            # x -> a x + b on t: (1,t,t^2) -> (1, at+b, a^2t^2+b^2)
            Ga.append(((1, 0, 0), (b, a, 0), (mul(b, b), 0, mul(a, a))))
    Ga.sort(key=lambda M: M != I3)
    run(Ga, 'AGL(1,q)')

# ---------------- order 18 configurations ----------------
Qr, Nr = (1, 2, 4), (3, 5, 6)

def build(case, prm):
    """returns (labels, sm, orbits, sj, D) : S-orbit labels, sigma on them, line-orbit labels, sigma on them,
    D[(m,j)] = subset of Z7; plus reps spec (nInv, forced-function) handled by caller."""
    if case in ('flag1', 'flag7_1'):
        A1, A2, A3 = prm
        L = ['P', 'a', 'b', 'c']; sm = {'P': 'P', 'a': 'b', 'b': 'c', 'c': 'a'}
        J = ['j0', 'j1', 'j2', 'j3']; sj = {'j0': 'j0', 'j1': 'j2', 'j2': 'j3', 'j3': 'j1'}
        m2 = lambda A, c: frozenset(c * x % 7 for x in A)
        D = {('P', j): frozenset([0]) for j in J}
        for w in 'abc': D[w, 'j0'] = frozenset([0])
        D['a', 'j1'], D['a', 'j2'], D['a', 'j3'] = map(frozenset, (A1, A2, A3))
        D['b', 'j2'], D['b', 'j3'], D['b', 'j1'] = m2(A1, 2), m2(A2, 2), m2(A3, 2)
        D['c', 'j3'], D['c', 'j1'], D['c', 'j2'] = m2(A1, 4), m2(A2, 4), m2(A3, 4)
    elif case == 'flag7_4':
        a = prm
        L = [1, 2, 3, 4]; sm = {m: m for m in L}
        J = ['j0', 'j1', 'j2', 'j3']; sj = {'j0': 'j0', 'j1': 'j2', 'j2': 'j3', 'j3': 'j1'}
        D = {}
        for i, m in enumerate(L):
            D[m, 'j0'] = frozenset([0]); D[m, 'j1'] = frozenset([a[i] % 7]); D[m, 'j2'] = frozenset([2 * a[i] % 7]); D[m, 'j3'] = frozenset([4 * a[i] % 7])
    elif case == 'sub1':
        f = prm
        L = ['P', 'a', 'b', 'c']; sm = {'P': 'P', 'a': 'b', 'b': 'c', 'c': 'a'}
        J = [1, 2, 3, 4]; sj = {j: j for j in J}
        D = {}
        for r in J:
            D['P', r] = frozenset([0]); D['a', r] = frozenset([f[r - 1] % 7])
            D['b', r] = frozenset([2 * f[r - 1] % 7]); D['c', r] = frozenset([4 * f[r - 1] % 7])
    elif case == 'sub4':
        pi, E = prm   # pi: tuple, pi[i-1] = pi(i); E: dict m -> Qr/Nr
        L = [1, 2, 3, 4]; sm = {m: m for m in L}
        J = [1, 2, 3, 4]; sj = {j: j for j in J}
        D = {}
        for i in J:
            D[i, i] = frozenset([0]); D[pi[i - 1], i] = frozenset(E[pi[i - 1]])
    return L, sm, J, sj, D

def order18(case, prm, extra=None):
    L, sm, J, sj, D = build(case, prm)
    Spts = [(m, t) for m in L for t in range(7)]; si = {p: k for k, p in enumerate(Spts)}
    sig = tuple(si[(sm[m], 2 * t % 7)] for (m, t) in Spts)
    tau = tuple(si[(m, (t + 1) % 7)] for (m, t) in Spts)
    ident = tuple(range(28))
    G = []
    for v in range(3):
        for u in range(7):
            g = ident
            for _ in range(v): g = compose(sig, g)
            for _ in range(u): g = compose(tau, g)
            G.append(g)
    assert len(set(G)) == 21 and G[0] == ident
    # sigma-compatibility of D
    for (m, j), A in D.items():
        assert D.get((sm[m], sj[j]), frozenset()) == frozenset(2 * x % 7 for x in A), (m, j)
    four = {}
    for j in J:
        for s in range(7):
            four[j, s] = frozenset(si[(m, (t + s) % 7)] for m in L for t in D.get((m, j), ()))
    F = list(four.values())
    if any(len(B) != 4 for B in F): return 'bad: four-line size'
    cov = {}
    for B in F:
        for p in itertools.combinations(sorted(B), 2): cov[p] = cov.get(p, 0) + 1
    if any(v > 1 for v in cov.values()): return 'bad: two S-points on two four-lines'
    if any(sum(x in B for B in F) != 4 for x in range(28)): return 'bad: S-point not on 4 four-lines'
    two = [frozenset(p) for p in itertools.combinations(range(28), 2) if p not in cov]
    assert len(two) == 210
    blocks = F + two
    bidx = {B: i for i, B in enumerate(blocks)}
    for g in G:
        for B in blocks: assert frozenset(g[x] for x in B) in bidx
    sg_i = 7  # G[7] = sigma
    assert G[7] == sig
    H = [0, 7, 14]
    fixedB = [i for i, B in enumerate(blocks) if frozenset(sig[x] for x in B) == B]
    reps = []
    if case == 'flag1':
        assert fixedB == [bidx[four['j0', 0]]]
        reps = [([0], {}) for _ in range(15)]
    elif case == 'flag7_1':
        assert fixedB == [bidx[four['j0', 0]]]
        reps = [(H, {fixedB[0]: 1}) for _ in range(6)] + [([0], {}) for _ in range(13)]
    elif case == 'flag7_4':
        assert fixedB == [bidx[four['j0', 0]]]
        reps = [(H, {fixedB[0]: 1}) for _ in range(3)] + [([0], {}) for _ in range(14)]
    elif case == 'sub1':
        ls = [bidx[four[r, 0]] for r in J]; assert sorted(fixedB) == sorted(ls)
        reps = [(H, {ls[r]: int(r == rr) for r in range(4)}) for rr in range(4) for _ in range(3)] + [([0], {}) for _ in range(11)]
    elif case == 'sub4':
        # PG(2,3), oval O = 4 points; labels: oval point m <-> S-orbit m (fixed point (m,0)); tangent T_m
        pts, lines, oval = extra
        tang = {m: [l for l in range(13) if oval[m - 1] in lines[l] and len(lines[l] & set(oval)) == 1][0] for m in L}
        fx = {}
        for m in L: fx[bidx[four[m, 0]]] = lines[tang[m]]
        for a_, b_ in itertools.combinations(L, 2):
            Bk = bidx[frozenset([si[(a_, 0)], si[(b_, 0)]])]
            fx[Bk] = [l for l in lines if oval[a_ - 1] in l and oval[b_ - 1] in l][0]
        assert sorted(fx) == sorted(fixedB)
        for p in range(13):
            if p in oval: continue
            reps.append((H, {Bk: int(p in ln) for Bk, ln in fx.items()}))
        reps += [([0], {}) for _ in range(12)]
    ok, dt, res = solve(28, blocks, G, reps)
    return ('SAT' if ok else 'UNSAT') + f' {dt:.1f}s'

def pg23():
    F3 = [(x, y, z) for x in range(3) for y in range(3) for z in range(3) if (x, y, z) != (0, 0, 0)]
    pts = [v for v in F3 if v[[t for t in range(3) if v[t]][0]] == 1]
    lines = [frozenset(i for i, p in enumerate(pts) if sum(p[t] * l[t] for t in range(3)) % 3 == 0) for l in pts]
    for C in itertools.combinations(range(13), 4):
        if all(len(l & set(C)) <= 2 for l in lines): return pts, lines, list(C)

if __name__ == '__main__':
    sys.path.insert(0, __file__.rsplit('\\', 1)[0] + '\\net5'); import idle  # noqa
    case = sys.argv[1]
    if '--R1' in sys.argv:
        REDUNDANT = (int(sys.argv[2]) + 1) if case == 'validate' else 19
        print('with redundant block-degree constraints (R1)', flush=True)
    only4 = '--only4cycle' in sys.argv
    if case == 'validate':
        validate(int(sys.argv[2]))
    elif case in ('flag1', 'flag7_1'):
        # enumerate A1,A2,A3 (total size 3), up to scaling t -> c t and rotation (A1,A2,A3) -> (A2,A3,A1)
        subs = [frozenset(c) for r in range(4) for c in itertools.combinations(range(7), r)]
        canon = set(); cands = []
        for A in itertools.product(subs, repeat=3):
            if sum(map(len, A)) != 3: continue
            forms = []
            for c in range(1, 7):
                B = [frozenset(c * x % 7 for x in X) for X in A]
                for k in range(3):
                    R = B[k:] + B[:k]; forms.append(tuple(tuple(sorted(X)) for X in R))
            key = min(forms)
            if key in canon: continue
            canon.add(key); cands.append(A)
        print(case, 'candidate (A1,A2,A3) up to symmetry:', len(cands), flush=True)
        for A in cands:
            r = order18(case, A)
            print(case, [sorted(X) for X in A], r, flush=True)
    elif case == 'flag7_4':
        for a in [(0, 1, 2, 3), (0, 1, 2, 4)]:
            print(case, a, order18(case, a), flush=True)
    elif case == 'sub1':
        for f in [(0, 1, 2, 3), (0, 1, 2, 4)]:
            print(case, f, order18(case, f), flush=True)
    elif case == 'sub4':
        extra = pg23()
        canon = set()
        for pi in itertools.permutations([1, 2, 3, 4]):
            if any(pi[i] == i + 1 for i in range(4)): continue
            if only4 and pi[pi[0] - 1] == 1: continue
            for Es in itertools.product([Qr, Nr], repeat=4):
                forms = []
                for perm in itertools.permutations([1, 2, 3, 4]):
                    p = dict(zip([1, 2, 3, 4], perm))
                    pi2 = {p[i]: p[pi[i - 1]] for i in range(1, 5)}
                    for neg in (False, True):
                        E2 = {p[m]: (Es[m - 1] if not neg else (Nr if Es[m - 1] == Qr else Qr)) for m in range(1, 5)}
                        forms.append((tuple(pi2[i] for i in range(1, 5)), tuple(E2[i] for i in range(1, 5))))
                key = min(forms)
                if key in canon: continue
                canon.add(key)
                E = dict(zip([1, 2, 3, 4], Es))
                print(case, 'pi', pi, 'E', ['Q' if Es[i] == Qr else 'N' for i in range(4)], order18(case, (pi, E), extra), flush=True)
