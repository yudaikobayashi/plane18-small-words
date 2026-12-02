# Complete model (order21_rest.md, section C): the partition model of o21_part.py plus the 0-lines.
# Points: S (given) and the non-S points (orbit reps r with stabilizer H_r).  Lines: S-lines = blocks (fixed),
# each non-S point carries its partition part(z) (the S-lines through it); 0-lines = orbit reps l with stabilizer H_l,
# given as sets of n+1 non-S points.  Conditions (projective plane of order n with this G-action, this S):
#   (P1) S-disjoint block pairs lie in exactly one common partition (o21_part.py);
#   (P2) any two distinct non-S points lie on exactly one common line (an S-line or a 0-line);
#   (D)  [optional, implied] every 0-line meets every S-line in exactly one (non-S) point.
# Together with |0-line| = n+1 and |S-line| = n+1 this is equivalent to the existence of the plane.
# usage: o21_full.py validate q | flag1 | flag7_1 | flag7_4 | sub1 | sub4   [--dual]
import sys, os, itertools, time
D_ = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, D_); sys.path.insert(0, os.path.join(D_, 'net5'))
from pysat.solvers import Cadical153
from pysat.card import CardEnc, EncType
from pysat.formula import IDPool
import o21_part as P

def solve_full(nS, blocks, G, reps, lreps, n, dual=False, symbreak=True, verbose=True):
    """reps: (H, forced_blocks, tag); lreps: (H, forced_points {(r, gi_index_of_coset_rep=0 for identity): 0/1}, tag).
    Forced points refer to (r, 0) = the representative itself (coset of the identity)."""
    s = Cadical153(); pool = IDPool(); ncl = [0]
    def add(c): s.add_clause(c); ncl[0] += 1
    def addall(cs):
        for c in cs: add(c)
    nb = len(blocks); bidx = {B: i for i, B in enumerate(blocks)}
    gidx = {g: i for i, g in enumerate(G)}
    img = [[bidx[frozenset(g[x] for x in B)] for B in blocks] for g in G]
    Ginv = [gidx[P.inverse(g)] for g in G]
    mul = [[gidx[P.compose(G[a], G[b])] for b in range(len(G))] for a in range(len(G))]
    y = lambda r, B: pool.id(('y', r, B))
    through = [[B for B in range(nb) if x in blocks[B]] for x in range(nS)]
    # cosets, global point ids, action on non-S points
    cosets = []; cosetOf = []
    for r, (H, forced, tag) in enumerate(reps):
        cs = []; cof = {}
        for gi in range(len(G)):
            if gi in cof: continue
            ci = len(cs); cs.append(gi)
            for h in H: cof[mul[gi][h]] = ci
        cosets.append(cs); cosetOf.append(cof)
    pts = [(r, ci) for r in range(len(reps)) for ci in range(len(cosets[r]))]
    pid = {p: k for k, p in enumerate(pts)}; NP = len(pts)
    act = [[pid[(r, cosetOf[r][mul[g][cosets[r][ci]]])] for (r, ci) in pts] for g in range(len(G))]
    inB = lambda p, B: y(pts[p][0], img[Ginv[cosets[pts[p][0]][pts[p][1]]]][B])   # B in part(p)
    # --- partitions (as in o21_part.solve)
    for r, (H, forced, tag) in enumerate(reps):
        for h in H:
            for B in range(nb):
                if img[h][B] != B: add([-y(r, B), y(r, img[h][B])])
        for B, v in forced.items(): add([y(r, B)] if v else [-y(r, B)])
        for x in range(nS):
            addall(CardEnc.equals([y(r, B) for B in through[x]], 1, vpool=pool, encoding=EncType.pairwise).clauses)
    andv = {}
    def AND(a, b):
        a, b = min(a, b), max(a, b)
        if (a, b) not in andv:
            v = pool.id(('and', a, b)); andv[a, b] = v
            add([-v, a]); add([-v, b]); add([v, -a, -b])
        return andv[a, b]
    def exactly_one(lits):
        cnt = {}
        for l in lits: cnt[l] = cnt.get(l, 0) + 1
        for l, c in cnt.items():
            if c > 1: add([-l])
        u = list(cnt); add(u)
        addall(CardEnc.atmost(u, 1, vpool=pool, encoding=EncType.seqcounter).clauses)
    disj = [(i, j) for i in range(nb) for j in range(i + 1, nb) if not (blocks[i] & blocks[j])]
    seen = set(); orbreps = []
    for (i, j) in disj:
        if (i, j) in seen: continue
        orbreps.append((i, j))
        for gi in range(len(G)):
            a, b = img[gi][i], img[gi][j]; seen.add((min(a, b), max(a, b)))
    for (i, j) in orbreps:   # (P1)
        exactly_one([AND(inB(p, i), inB(p, j)) for p in range(NP)])
    # --- 0-lines
    w = lambda l, p: pool.id(('w', l, p))
    lcos = []
    for l, (H, forced, tag) in enumerate(lreps):
        for h in H:
            for p in range(NP):
                if act[h][p] != p: add([-w(l, p), w(l, act[h][p])])
        for (r, ci), v in forced.items(): add([w(l, pid[(r, ci)])] if v else [-w(l, pid[(r, ci)])])
        addall(CardEnc.equals([w(l, p) for p in range(NP)], n + 1, vpool=pool, encoding=EncType.totalizer).clauses)
        cs = []; got = set()
        for gi in range(len(G)):
            key = frozenset(mul[gi][h] for h in H)
            if key not in got: got.add(key); cs.append(gi)
        lcos.append(cs)
    onL = lambda l, h, p: w(l, act[Ginv[h]][p])    # p in h(l)
    # (P2) point pairs
    pseen = set(); prs = 0
    for p in range(NP):
        for q in range(p + 1, NP):
            if (p, q) in pseen: continue
            for g in range(len(G)):
                a, b = act[g][p], act[g][q]; pseen.add((min(a, b), max(a, b)))
            lits = [AND(inB(p, B), inB(q, B)) for B in range(nb)]
            lits += [AND(onL(l, h, p), onL(l, h, q)) for l in range(len(lreps)) for h in lcos[l]]
            exactly_one(lits); prs += 1
    if dual:   # (D) 0-line rep l meets each block in exactly one point
        for l in range(len(lreps)):
            for B in range(nb):
                exactly_one([AND(w(l, p), inB(p, B)) for p in range(NP)])
    if symbreak:
        def lexle(a, b, strict=False):
            e = pool.id(('lex', ncl[0], -1)); add([e])
            for i in range(len(a)):
                add([-e, -a[i], b[i]])
                e2 = pool.id(('lex', ncl[0], i)); add([-e, a[i], b[i], e2]); add([-e, -a[i], -b[i], e2]); e = e2
            if strict: add([-e])
        for r, (H, forced, tag) in enumerate(reps):
            if len(H) == 1:
                for gi in range(1, len(G)):
                    lexle([y(r, B) for B in range(nb)], [y(r, img[Ginv[gi]][B]) for B in range(nb)])
        def chain(items, vec):
            for k in range(len(items)):
                for k2 in range(k + 1, len(items)):
                    if items[k][0] == items[k2][0] and items[k][1] == items[k2][1] and items[k][2] == items[k2][2]:
                        lexle(vec(k), vec(k2), strict=True); break
        chain(reps, lambda r: [y(r, B) for B in range(nb)])
        for l, (H, forced, tag) in enumerate(lreps):
            if len(H) == 1:
                for gi in range(1, len(G)):
                    lexle([w(l, p) for p in range(NP)], [w(l, act[Ginv[gi]][p]) for p in range(NP)])
        chain(lreps, lambda l: [w(l, p) for p in range(NP)])
    if verbose:
        print(f'  blocks {nb}, non-S points {NP}, 0-line reps {len(lreps)} ({sum(len(c) for c in lcos)} lines), '
              f'point-pair orbits {prs}, vars {pool.top}, clauses {ncl[0]}', flush=True)
    t0 = time.time(); ok = s.solve(); dt = time.time() - t0
    if ok:   # independent check: build the incidence structure and verify it is a projective plane
        mdl = set(l for l in s.get_model() if l > 0)
        lines = []
        for B in range(nb):
            lines.append(set(('S', x) for x in blocks[B]) | set(('N', p) for p in range(NP) if inB(p, B) in mdl))
        for l in range(len(lreps)):
            for h in lcos[l]:
                lines.append(set(('N', p) for p in range(NP) if onL(l, h, p) in mdl))
        allp = [('S', x) for x in range(nS)] + [('N', p) for p in range(NP)]
        assert len(lines) == len(allp) == n * n + n + 1 and all(len(L) == n + 1 for L in lines)
        for a, b in itertools.combinations(allp, 2):
            assert sum(1 for L in lines if a in L and b in L) == 1
        print('  solution verified: projective plane of order', n, flush=True)
    s.delete()
    return ok, dt

def validate(q):
    """PG(2,q) hyperoval with a group: must be SAT (a solution is the plane itself)."""
    mul = P.gf(q)
    pts = []
    for v in itertools.product(range(q), repeat=3):
        if v == (0, 0, 0): continue
        f = [x for x in v if x][0]; inv = [b for b in range(1, q) if mul(f, b) == 1][0]
        wv = tuple(mul(inv, x) for x in v)
        if wv not in pts: pts.append(wv)
    dot = lambda p, l: mul(p[0], l[0]) ^ mul(p[1], l[1]) ^ mul(p[2], l[2])
    lines = [frozenset(i for i, p in enumerate(pts) if dot(p, l) == 0) for l in pts]
    O = [pts.index((1, t, mul(t, t))) for t in range(q)] + [pts.index((0, 0, 1)), pts.index((0, 1, 0))]
    Sset = {p: k for k, p in enumerate(O)}
    blocks = sorted(set(frozenset(Sset[p] for p in L if p in Sset) for L in lines if L & set(O)), key=sorted)
    def act(M, p):
        v = [mul(M[r][0], p[0]) ^ mul(M[r][1], p[1]) ^ mul(M[r][2], p[2]) for r in range(3)]
        f = [x for x in v if x][0]; inv = [b for b in range(1, q) if mul(f, b) == 1][0]
        return pts.index(tuple(mul(inv, x) for x in v))
    I3 = ((1, 0, 0), (0, 1, 0), (0, 0, 1))
    groups = {'multiplicative Z_{q-1}': [((1, 0, 0), (0, a, 0), (0, 0, mul(a, a))) for a in range(1, q)],
              'AGL(1,q)': sorted([((1, 0, 0), (b, a, 0), (mul(b, b), 0, mul(a, a))) for a in range(1, q) for b in range(q)],
                                 key=lambda M: M != I3)}
    for name, mats in groups.items():
        pf = [tuple(act(M, p) for p in pts) for M in mats]
        G = [tuple(Sset[g[O[k]]] for k in range(len(O))) for g in pf]
        bl = {B: i for i, B in enumerate(blocks)}
        reps = []; repz = []; done = set()
        for z in range(len(pts)):
            if z in Sset or z in done: continue
            done |= set(g[z] for g in pf)
            H = [gi for gi, g in enumerate(pf) if g[z] == z]
            forced = {}
            if len(H) > 1:
                for i, B in enumerate(blocks):
                    if all(bl[frozenset(G[h][x] for x in B)] == i for h in H):
                        L = [L for L in lines if frozenset(Sset[p] for p in L if p in Sset) == B][0]
                        forced[i] = int(z in L)
            reps.append((H, forced, z)); repz.append(z)
        lreps = []; done = set()
        for li, L in enumerate(lines):
            if L & set(O) or li in done: continue
            done |= set(lines.index(frozenset(g[x] for x in L)) for g in pf)
            H = [gi for gi, g in enumerate(pf) if frozenset(g[x] for x in L) == L]
            forced = {}
            if len(H) > 1:
                for r, z in enumerate(repz):
                    if len(reps[r][0]) > 1 and all(pf[h][z] == z for h in H): forced[(r, 0)] = int(z in L)
            lreps.append((H, forced, li))
        ok, dt = solve_full(len(O), blocks, G, reps, lreps, q, dual='--dual' in sys.argv)
        print(f'validate PG(2,{q}) hyperoval, group {name} (order {len(G)}): {"SAT" if ok else "UNSAT"} {dt:.1f}s', flush=True)

cap = {}
def _fake(nS, blocks, G, reps, **kw):
    cap.update(nS=nS, blocks=blocks, G=G, reps=reps); return True, 0.0, None

def order18_full(case, prm):
    P.solve = _fake
    extra = P.pg23() if case == 'sub4' else None
    r = P.order18(case, prm, extra) if extra else P.order18(case, prm)
    if isinstance(r, str) and r.startswith('bad'): return r
    nS, blocks, G, reps0 = cap['nS'], cap['blocks'], cap['G'], cap['reps']
    H = [0, 7, 14]; triv = [0]
    reps = []; lreps = []
    if case == 'flag1':
        reps = [(h, f, 't') for (h, f) in reps0]
        lreps = [(triv, {}, 't') for _ in range(5)]
    elif case in ('flag7_1', 'flag7_4'):
        ninv = sum(1 for (h, f) in reps0 if len(h) > 1)
        reps = [(h, f, ('Q' if k == 0 else 'x') if len(h) > 1 else 't') for k, (h, f) in enumerate(reps0)]
        # fixed 0-lines L_1..L_6 through Q (rep 0); other fixed non-S points (on l, not Q) are not on them
        lreps = [(H, {(k, 0): int(k == 0) for k in range(ninv)}, 'L') for _ in range(6)] + [(triv, {}, 't') for _ in range(3)]
    elif case == 'sub1':
        pts, lines, _ = P.pg23()
        Pp = 0; thr = [l for l in range(13) if Pp in lines[l]]          # l_1..l_4 = lines through P
        others = [p for p in range(13) if p != Pp]
        Lb = [bidx for bidx in range(4)]   # four-line blocks l_r at s=0 are blocks index r*7 (see build order)
        fb = {r: blocks.index(cap_four(blocks, G, r)) for r in range(4)}
        reps = []
        for p in others:
            reps.append((H, {fb[r]: int(p in lines[thr[r]]) for r in range(4)}, ('pi0', p)))
        reps += [(triv, {}, 't') for _ in range(11)]
        zero = [l for l in range(13) if Pp not in lines[l]]
        lreps = [(H, {(k, 0): int(others[k] in lines[l]) for k in range(12)}, ('pi0', l)) for l in zero] + [(triv, {}, 't') for _ in range(2)]
    elif case == 'sub4':
        pts, lines, oval = extra
        offo = [p for p in range(13) if p not in oval]
        assert len([1 for (h, f) in reps0 if len(h) > 1]) == 9
        reps = [(h, f, ('pi0', offo[k]) if len(h) > 1 else 't') for k, (h, f) in enumerate(reps0)]
        pas = [l for l in range(13) if not (lines[l] & set(oval))]
        lreps = [(H, {(k, 0): int(offo[k] in lines[l]) for k in range(9)}, ('pi0', l)) for l in pas] + [(triv, {}, 't') for _ in range(4)]
    ok, dt = solve_full(nS, blocks, G, reps, lreps, 18, dual='--dual' in sys.argv)
    return ('SAT' if ok else 'UNSAT') + f' {dt:.1f}s'

def cap_four(blocks, G, r):
    # block l_r at s = 0 in o21_part.build('sub1'): the four-lines are listed first, orbit by orbit (7 each)
    return blocks[7 * r]

if __name__ == '__main__':
    import idle  # noqa
    case = sys.argv[1]
    if case == 'validate':
        validate(int(sys.argv[2]))
    elif case in ('flag1', 'flag7_1'):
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
        for A in cands:
            r = order18_full(case, A)
            if not r.startswith('bad'): print(case, [sorted(X) for X in A], r, flush=True)
    elif case in ('flag7_4', 'sub1'):
        for a in [(0, 1, 2, 3), (0, 1, 2, 4)]:
            print(case, a, order18_full(case, a), flush=True)
    elif case == 'sub4':
        for pi, Es in [((2, 3, 4, 1), 'QQQQ'), ((2, 3, 4, 1), 'QQQN'), ((2, 3, 4, 1), 'QQNN'), ((2, 3, 4, 1), 'QNQN'),
                       ((2, 1, 4, 3), 'QQQQ'), ((2, 1, 4, 3), 'QQNN')]:
            E = {m + 1: (P.Qr if Es[m] == 'Q' else P.Nr) for m in range(4)}
            print(case, pi, Es, order18_full(case, (pi, E)), flush=True)
