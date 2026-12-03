"""Q-pencil model for a minimum-weight word of C_3^perp invariant under an order-3 collineation g of flag type F_k
(agents/w26_sym.md).

Setting (n = 18: two STS(13); n = 9: two Fano planes).  g fixes P+ in S+, P- in S-, axis l = P+P- (a (1,1) line),
centre Q in l outside S; the lines through Q are l, the fixed blocks (orbit-blocks) of S+ and S-, the (1,1) lines
x M_Q(x) for x in L+_Q \\ {P+}, and the (0,0) lines (t = k - 1 - 2 f_b of them fixed, the rest in 3-cycles).
These n+1 lines are the COLUMNS.  ROWS are the S-lines (blocks and (1,1) lines) not through Q.
Variable y[r][m] = the point r ∩ m (a point of m other than Q).  Constraints:
  (A) for each S point x and column m not through x: the n rows through x hit m in n distinct points (bijection);
  (B) two rows meeting outside S agree in exactly one column (two rows through a common S point: implied by (A));
  (G) y[g r][g m] = g(y[r][m]);  (L) symmetry breaking for the labels of outside points on l.
Outside points of a column m != l are named by the row through P+ that hits them (this fixes all P+ rows).
The (0,0) lines not through Q are not modelled (relaxation): SAT does not mean existence.

usage:
  python w26_sym_model.py validate             # n = 9: plug the real Hughes data (must be feasible) and solve from scratch
  python w26_sym_model.py run18 [timeout]      # n = 18: all cases, results appended to w26_sym_model18.jsonl (resumable)
"""
import sys, os, json, time, itertools, ctypes
from collections import Counter, defaultdict
from ortools.sat.python import cp_model

try:
    ctypes.windll.kernel32.SetPriorityClass(ctypes.windll.kernel32.GetCurrentProcess(), 0x40)
except Exception:
    pass

HERE = os.path.dirname(os.path.abspath(__file__))


def fs(*a):
    return frozenset(a)


class Case:
    """abstract data: v, blocks (frozensets of S points; S+ = 0..v-1, S- = v..2v-1), g (tuple on 0..2v-1),
    Pp, Pm, MQ (dict x -> y for the non-l (1,1) lines through Q), k, n"""

    def __init__(self, n, v, blocks, g, MQ, k):
        self.n, self.v, self.k = n, v, k
        self.blocks = [frozenset(b) for b in blocks]
        self.g = tuple(g)
        fixed = [x for x in range(2 * v) if g[x] == x]
        self.Pp = [x for x in fixed if x < v][0]
        self.Pm = [x for x in fixed if x >= v][0]
        self.MQ = dict(MQ)
        self.build_lines()

    def gS(self, s):  # image of an S-line (frozenset)
        return frozenset(self.g[x] for x in s)

    def build_lines(self):
        n, v, g = self.n, self.v, self.g
        Splus, Sminus = range(v), range(v, 2 * v)
        cells = [fs(x, y) for x in Splus for y in Sminus]
        self.Slines = self.blocks + cells
        fb = [b for b in self.blocks if self.gS(b) == b]
        self.fb = fb
        fbp = [b for b in fb if min(b) < v]
        f_b = len(fbp)
        ell = fs(self.Pp, self.Pm)
        qcells = [fs(x, y) for x, y in self.MQ.items()]
        Lp = set(Splus) - set().union(*fbp) - {self.Pp}
        assert set(self.MQ) == Lp, (self.MQ, Lp)
        for x, y in self.MQ.items():
            assert self.MQ[g[x]] == g[y]
        c0 = n + 1 - (1 + len(fb) + len(qcells))
        t = self.k - 1 - len(fb)
        assert 0 <= t <= c0 and (c0 - t) % 3 == 0, (c0, t)
        self.t = t
        cols = [('S', ell)] + [('S', b) for b in fb] + [('S', c) for c in qcells]
        cols += [('Zf', j) for j in range(t)] + [('Z', o, i) for o in range((c0 - t) // 3) for i in range(3)]
        self.cols = cols
        colS = set(c[1] for c in cols if c[0] == 'S')
        self.rows = [s for s in self.Slines if s not in colS]
        self.rowid = {s: i for i, s in enumerate(self.rows)}
        self.colid = {c: i for i, c in enumerate(cols)}
        assert len(cols) == n + 1

    def gcol(self, c):
        if c[0] == 'S':
            return ('S', self.gS(c[1]))
        if c[0] == 'Zf':
            return c
        return ('Z', c[1], (c[2] + 1) % 3)

    def colS(self, c):
        return c[1] if c[0] == 'S' else frozenset()

    def symbols(self):
        """symbols of each column; outside points of m != l named ('pr', m, r) with r the P+ row"""
        n, Pp = self.n, self.Pp
        self.prow = [r for r in self.rows if Pp in r]
        assert len(self.prow) == n
        syms = []
        for ci, c in enumerate(self.cols):
            S = self.colS(c)
            if ci == 0:
                k = self.k
                no = (n + 1 - k) // 3
                sy = [('s', x) for x in sorted(S)] + [('F', j) for j in range(k - 3)] + \
                     [('O', o, i) for o in range(no) for i in range(3)]
            else:
                sy = [('s', x) for x in sorted(S)] + [('pr', ci, self.rowid[r]) for r in self.prow if not (r & S)]
            assert len(sy) == n, (c, len(sy))
            syms.append(sy)
        self.syms = syms
        self.symid = [{s: i for i, s in enumerate(sy)} for sy in syms]

    def gsym(self, ci, s):
        """image under g of symbol s of column ci (lands in column gcol)"""
        if s[0] == 's':
            return ('s', self.g[s[1]])
        if s[0] == 'F':
            return s
        if s[0] == 'O':
            return ('O', s[1], (s[2] + 1) % 3)
        _, m, r = s
        gm = self.colid[self.gcol(self.cols[m])]
        return ('pr', gm, self.rowid[self.gS(self.rows[r])])


def build_model(C, truth=None, symbreak=True, extra=None, useB=True, pairfilter=None):
    C.symbols()
    n = C.n
    M = cp_model.CpModel()
    R, K = len(C.rows), len(C.cols)
    y = [[None] * K for _ in range(R)]
    const = [[None] * K for _ in range(R)]
    for ri, r in enumerate(C.rows):
        for ci, c in enumerate(C.cols):
            S = C.colS(c)
            inter = r & S
            if inter:
                x = next(iter(inter))
                const[ri][ci] = C.symid[ci][('s', x)]
            elif C.Pp in r and ci != 0:
                const[ri][ci] = C.symid[ci][('pr', ci, ri)]
            else:
                # outside symbols of this column
                dom = [i for i, s in enumerate(C.syms[ci]) if s[0] != 's']
                y[ri][ci] = M.NewIntVarFromDomain(cp_model.Domain.FromValues(dom), f'y{ri}_{ci}')
    def term(ri, ci):
        return y[ri][ci] if y[ri][ci] is not None else const[ri][ci]
    # (G) equivariance
    ng = 0
    for ri, r in enumerate(C.rows):
        gr = C.rowid[C.gS(r)]
        for ci, c in enumerate(C.cols):
            gc = C.colid[C.gcol(c)]
            if y[ri][ci] is None and y[gr][gc] is None:
                # check consistency of constants
                s = C.syms[ci][const[ri][ci]]
                assert C.symid[gc][C.gsym(ci, s)] == const[gr][gc], (r, c)
                continue
            if y[ri][ci] is None:
                s = C.syms[ci][const[ri][ci]]
                M.Add(y[gr][gc] == C.symid[gc][C.gsym(ci, s)])
                continue
            # y[gr][gc] = gmap(y[ri][ci]) : table constraint
            tab = [(a, C.symid[gc][C.gsym(ci, C.syms[ci][a])]) for a in range(n)]
            M.AddAllowedAssignments([y[ri][ci], term(gr, gc)] if y[gr][gc] is not None else [y[ri][ci], M.NewConstant(const[gr][gc])], tab)
            ng += 1
    # (A) bijections
    rows_through = defaultdict(list)
    for ri, r in enumerate(C.rows):
        for x in r:
            rows_through[x].append(ri)
    nA = 0
    for x in range(2 * C.v):
        rt = rows_through[x]
        assert len(rt) == n, (x, len(rt))
        for ci, c in enumerate(C.cols):
            if x in C.colS(c):
                continue
            terms = [term(ri, ci) for ri in rt]
            if all(isinstance(t_, int) for t_ in terms):
                assert len(set(terms)) == n
                continue
            M.AddAllDifferent(terms)
            nA += 1
    # (B) pairs meeting outside S, up to g
    seen = set()
    nB = 0
    for a in range(R if useB else 0):
        for b in range(a + 1, R):
            if C.rows[a] & C.rows[b]:
                continue
            if pairfilter is not None and not pairfilter(C, C.rows[a], C.rows[b]):
                continue
            key = frozenset((a, b))
            if key in seen:
                continue
            ra, rb = C.rows[a], C.rows[b]
            for _ in range(3):
                seen.add(frozenset((C.rowid[ra], C.rowid[rb])))
                ra, rb = C.gS(ra), C.gS(rb)
            es = []
            for ci in range(K):
                ta, tb = term(a, ci), term(b, ci)
                if isinstance(ta, int) and isinstance(tb, int):
                    if ta == tb:
                        es.append(1)
                    continue
                # if one is constant S symbol -> can't agree (other is outside)
                if isinstance(ta, int) and C.syms[ci][ta][0] == 's':
                    continue
                if isinstance(tb, int) and C.syms[ci][tb][0] == 's':
                    continue
                e = M.NewBoolVar('')
                M.Add(ta == tb).OnlyEnforceIf(e)
                M.Add(ta != tb).OnlyEnforceIf(e.Not())
                es.append(e)
            M.Add(sum(es) == 1)
            nB += 1
    # (L) symmetry breaking on l: order of first appearance along the rows through a non-fixed S+ point x0
    if symbreak and truth is None:
        x0 = min(x for x in range(C.v) if C.g[x] != x)
        rt = rows_through[x0]
        sy = C.syms[0]
        outs = [i for i, s in enumerate(sy) if s[0] != 's']
        vr = [ri for ri in rt if y[ri][0] is not None]
        assert len(vr) == len(outs)
        pos = {}
        for s in outs:
            bs = []
            for idx, ri in enumerate(vr):
                b = M.NewBoolVar('')
                M.Add(y[ri][0] == s).OnlyEnforceIf(b)
                M.Add(y[ri][0] != s).OnlyEnforceIf(b.Not())
                bs.append((idx, b))
            M.AddExactlyOne([b for _, b in bs])
            pos[s] = sum(idx * b for idx, b in bs)
        Fs = [C.symid[0][s] for s in sy if s[0] == 'F']
        for a_, b_ in zip(Fs, Fs[1:]):
            M.Add(pos[a_] < pos[b_])
        no = (n + 1 - C.k) // 3
        for o in range(no):
            s0, s1, s2 = (C.symid[0][('O', o, i)] for i in range(3))
            M.Add(pos[s0] < pos[s1]); M.Add(pos[s0] < pos[s2])
            if o + 1 < no:
                M.Add(pos[s0] < pos[C.symid[0][('O', o + 1, 0)]])
    if truth is not None:
        for (ri, ci), s in truth.items():
            if y[ri][ci] is not None:
                M.Add(y[ri][ci] == C.symid[ci][s])
            else:
                assert C.syms[ci][const[ri][ci]] == s, ('const mismatch', C.rows[ri], C.cols[ci], s, C.syms[ci][const[ri][ci]])
    if extra:
        extra(M, C, y, const)
    stats = dict(rows=R, cols=K, nvar=sum(1 for r in y for v_ in r if v_ is not None), nA=nA, nB=nB, nG=ng)
    return M, y, stats


def solve(M, timeout, workers=4, log=False):
    S = cp_model.CpSolver()
    S.parameters.max_time_in_seconds = timeout
    S.parameters.num_workers = workers
    S.parameters.log_search_progress = log
    t0 = time.time()
    st = S.Solve(M)
    return S.StatusName(st), time.time() - t0, S


# ---------------- n = 9: Hughes validation ----------------
def hughes_case():
    import numpy as np
    sys.argv = [sys.argv[0], 'hughes9.npy', '1']
    import importlib
    H = importlib.import_module('w26_sym_hughes')  # runs the sample (1 word) and leaves data
    A, L, LT, N = H.A, H.L, H.LT, H.N
    out = []
    for (i, j) in H.pairs[:3]:
        Sp, Sm = sorted(H.fanos[i]), sorted(H.fanos[j])
        st = H.stabilizer(set(Sp), set(Sm))
        for P, Lm in st:
            if H.perm_order(P) == 3:
                out.append((Sp, Sm, P, Lm))
                break
    return H, out


def case_from_plane(H, Sp, Sm, P, Lm):
    A, L, LT, N = H.A, H.L, H.LT, H.N
    Sl = Sp + Sm
    idx = {p: i for i, p in enumerate(Sl)}
    v = len(Sp)
    Sset = set(Sl)
    blocks = []
    for l in range(N):
        inter = set(L[l]) & Sset
        if len(inter) == 3:
            blocks.append(frozenset(idx[p] for p in inter))
    g = [idx[int(P[p])] for p in Sl]
    fp = [p for p in range(N) if P[p] == p]
    fl = [l for l in range(N) if Lm[l] == l]
    ell = [l for l in fl if all(A[l, p] for p in fp)][0]
    Q = [p for p in fp if all(A[l, p] for l in fl)][0]
    k = len(fp)
    MQ = {}
    for l in range(N):
        if A[l, Q]:
            inter = set(L[l]) & Sset
            if len(inter) == 2 and l != ell:
                a, b = sorted(inter, key=lambda p: idx[p])
                MQ[idx[a]] = idx[b]
    C = Case(9, v, blocks, g, MQ, k)
    # map real lines through Q to columns, and rows
    line_of_S = {}
    for l in range(N):
        inter = frozenset(idx[p] for p in set(L[l]) & Sset)
        if inter:
            line_of_S[inter] = l
    colline = {}
    zfix = [l for l in range(N) if A[l, Q] and Lm[l] == l and not (set(L[l]) & Sset)]
    znf = [l for l in range(N) if A[l, Q] and Lm[l] != l and not (set(L[l]) & Sset)]
    for ci, c in enumerate(C.cols):
        if c[0] == 'S':
            colline[ci] = line_of_S[c[1]]
        elif c[0] == 'Zf':
            colline[ci] = zfix[c[1]]
    done = set()
    o = 0
    for l in znf:
        if l in done:
            continue
        cur = l
        for i in range(3):
            colline[C.colid[('Z', o, i)]] = cur
            done.add(cur)
            cur = int(Lm[cur])
        o += 1
    C.symbols()
    # symbols on l: fixed outside -> F_j, non-fixed -> orbits
    lpts = [p for p in L[ell] if p != Q and p not in Sset]
    fixed_out = [p for p in lpts if P[p] == p]
    lab = {}
    for j, p in enumerate(fixed_out):
        lab[p] = ('F', j)
    o = 0
    for p in lpts:
        if p in lab:
            continue
        cur = p
        for i in range(3):
            lab[cur] = ('O', o, i)
            cur = int(P[cur])
        o += 1
    Ppt = Sl[C.Pp]
    truth = {}
    for ri, r in enumerate(C.rows):
        lr = line_of_S[r]
        for ci in range(len(C.cols)):
            m = colline[ci]
            pts = set(L[lr]) & set(L[m])
            X = pts.pop()
            if X in Sset:
                s = ('s', idx[X])
            elif ci == 0:
                s = lab[X]
            else:
                pr = LT[Ppt, X]
                rS = frozenset(idx[p] for p in set(L[pr]) & Sset)
                s = ('pr', ci, C.rowid[rS])
            truth[(ri, ci)] = s
    return C, truth


def equivariant_matchings(blocks, g, v, Pp, Pm):
    """all g-equivariant bijections from L+_Q \\ {P+} to L-_Q \\ {P-}"""
    fb = [b for b in blocks if frozenset(g[x] for x in b) == b]
    Lp = sorted(set(range(v)) - set().union(*[b for b in fb if min(b) < v]) - {Pp})
    Lm = sorted(set(range(v, 2 * v)) - set().union(*[b for b in fb if min(b) >= v]) - {Pm})
    def orbs(X):
        seen, out = set(), []
        for x in X:
            if x in seen:
                continue
            o = [x, g[x], g[g[x]]]
            seen |= set(o)
            out.append(o)
        return out
    Op, Om = orbs(Lp), orbs(Lm)
    res = []
    for perm in itertools.permutations(range(len(Om))):
        for phases in itertools.product(range(3), repeat=len(Op)):
            MQ = {}
            for a, b in enumerate(perm):
                for i in range(3):
                    MQ[Op[a][i]] = Om[b][(i + phases[a]) % 3]
            res.append(MQ)
    return res


def validate():
    H, cases = hughes_case()
    print('order-9 validation, Hughes plane: words with an order-3 stabilizer element:', len(cases), flush=True)
    for (Sp, Sm, P, Lm) in cases[:2]:
        C, truth = case_from_plane(H, Sp, Sm, P, Lm)
        M, y, stats = build_model(C, truth=truth)
        st, dt, _ = solve(M, 60)
        print(f'  k={C.k} t={C.t}: real Hughes data plugged in -> {st} ({dt:.1f}s) {stats}', flush=True)
        # from scratch, all M_Q, both k
        for k in (4, 7):
            res = Counter()
            for MQ in equivariant_matchings(C.blocks, C.g, C.v, C.Pp, C.Pm):
                C2 = Case(9, C.v, C.blocks, C.g, MQ, k)
                M2, y2, stats2 = build_model(C2)
                st2, dt2, _ = solve(M2, 120)
                res[st2] += 1
            print(f'  from scratch k={k}: over all equivariant M_Q -> {dict(res)}', flush=True)


# ---------------- n = 18 ----------------
def cases18():
    from w26_sts13 import sts13
    from w26_sym_sts import auts, order
    D = sts13()
    reps = {}
    for name, B in D.items():
        A_ = auts(B)
        o3 = [a for a in A_ if order(a) == 3]
        # conjugacy classes of order-3 elements in Aut
        cls = []
        seen = set()
        for a in o3:
            if a in seen:
                continue
            cl = set()
            for h in A_:
                hinv = [0] * 13
                for i, x in enumerate(h):
                    hinv[x] = i
                cl.add(tuple(h[a[hinv[x]]] for x in range(13)))
            seen |= cl
            cls.append(a)
        reps[name] = (B, cls)
    out = []
    pairs = [('cyc', 'cyc'), ('cyc', 'non'), ('non', 'non')]
    for (a, b) in pairs:
        Ba, ca = reps[a]
        Bb, cb = reps[b]
        ga = ca[0]  # normalise g on S+ (g <-> g^2 swaps the two classes if there are two)
        for gb in cb:
            blocks = [frozenset(x) for x in Ba] + [frozenset(x + 13 for x in bl) for bl in Bb]
            g = list(ga) + [x + 13 for x in gb]
            out.append((f'{a}x{b}:{cb.index(gb)}', blocks, g))
    return out


def run18(timeout):
    fn = os.path.join(HERE, 'w26_sym_model18.jsonl')
    done = set()
    if os.path.exists(fn):
        for line in open(fn):
            d = json.loads(line)
            done.add(d['key'])
    for name, blocks, g in cases18():
        fixed = [x for x in range(26) if g[x] == x]
        Pp, Pm = fixed
        mqs = equivariant_matchings(blocks, g, 13, Pp, Pm)
        for k in (7, 13):
            for mi, MQ in enumerate(mqs):
                key = f'{name}|k={k}|MQ={mi}'
                if key in done:
                    continue
                C = Case(18, 13, blocks, g, MQ, k)
                M, y, stats = build_model(C)
                st, dt, _ = solve(M, timeout)
                rec = dict(key=key, status=st, time=round(dt, 1), **stats)
                print(rec, flush=True)
                with open(fn, 'a') as f:
                    f.write(json.dumps(rec) + '\n')


if __name__ == '__main__':
    os.chdir(HERE)
    sys.path.insert(0, HERE)
    if sys.argv[1] == 'validate':
        validate()
    elif sys.argv[1] == 'run18':
        run18(float(sys.argv[2]) if len(sys.argv) > 2 else 300)
