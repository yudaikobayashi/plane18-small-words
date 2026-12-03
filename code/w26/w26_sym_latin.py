"""Affine (Latin) form of the Q-pencil model of w26_sym_model.py (agents/w26_sym.md).
l = P+P- is taken as the line at infinity; an affine point is (column m through Q, line r through P+).
Each row c (S-line not through Q, P+) is a permutation m -> u[c][m] (index of the P+ line through c ∩ m)
plus its slope sl[c] = c ∩ l.  Constraints:
  (R) AllDifferent_m u[c][m]                      (c meets every P+ line once)
  (A) S point x, column m not through x: AllDifferent over the rows through x (on l: of the slopes)
  (B) rows c, d without common S point: sum_m [u_c = u_d] + [sl_c = sl_d] = 1
  (G) equivariance under g;  (L) symmetry breaking for the labels of the outside points of l.
usage:
  python w26_sym_latin.py validate
  python w26_sym_latin.py one case_idx k mq_idx timeout workers
  python w26_sym_latin.py run18 timeout workers      (all cases, resumable: w26_sym_latin18.jsonl)
"""
import sys, os, json, time, io, contextlib
from collections import Counter, defaultdict
from ortools.sat.python import cp_model
import w26_sym_model as W

HERE = os.path.dirname(os.path.abspath(__file__))


def build_latin(C, truth=None, symbreak=True):
    C.symbols()
    n = C.n
    Pp = C.Pp
    M = cp_model.CpModel()
    prow = C.prow                    # rows through P+ (n of them)
    pidx = {r: i for i, r in enumerate(prow)}
    def pline(x):                    # index of the P+ line through S point x (x != P+, x != P-)
        r = frozenset((Pp, x)) if x >= C.v else next(b for b in C.blocks if Pp in b and x in b)
        return pidx[r]
    rows = [r for r in C.rows if Pp not in r]
    rid = {r: i for i, r in enumerate(rows)}
    cols = list(range(1, len(C.cols)))   # non-l columns
    lsy = C.syms[0]
    lid = C.symid[0]
    u = {}
    sl = {}
    for i, r in enumerate(rows):
        inter = r & C.colS(C.cols[0])
        if inter:
            sl[i] = lid[('s', next(iter(inter)))]
        else:
            sl[i] = M.NewIntVarFromDomain(cp_model.Domain.FromValues([j for j, s in enumerate(lsy) if s[0] != 's']), '')
        for ci in cols:
            S = C.colS(C.cols[ci])
            it = r & S
            if it:
                u[i, ci] = pline(next(iter(it)))
            else:
                bad = [pline(x) for x in S]
                u[i, ci] = M.NewIntVarFromDomain(cp_model.Domain.FromValues([j for j in range(n) if j not in bad]), '')
    isv = lambda t: not isinstance(t, int)
    # (R)
    for i in range(len(rows)):
        M.AddAllDifferent([u[i, ci] for ci in cols])
    # (A)
    thr = defaultdict(list)
    for i, r in enumerate(rows):
        for x in r:
            thr[x].append(i)
    for x in range(2 * C.v):
        if x == Pp:
            continue
        rt = thr[x]
        # P+ row through x is a constant at every column: its index
        const_extra = pidx[frozenset((Pp, x)) if x >= C.v else next(b for b in C.blocks if Pp in b and x in b)] if x != C.Pm else None
        for ci in cols:
            if x in C.colS(C.cols[ci]):
                continue
            terms = [u[i, ci] for i in rt] + ([const_extra] if const_extra is not None else [])
            assert len(terms) == n, (x, len(terms))
            M.AddAllDifferent(terms)
        if x not in C.colS(C.cols[0]):
            terms = [sl[i] for i in rt] + ([lid[('s', Pp)]] if const_extra is not None else [])
            assert len(terms) == n
            M.AddAllDifferent(terms)
    # (G)
    gp = [pidx[C.gS(r)] for r in prow]
    gl = [lid[C.gsym(0, s)] for s in lsy]
    for i, r in enumerate(rows):
        gi = rid[C.gS(r)]
        for ci in cols:
            gc = C.colid[C.gcol(C.cols[ci])]
            a, b = u[i, ci], u[gi, gc]
            if not isv(a):
                if isv(b):
                    M.Add(b == gp[a])
                else:
                    assert b == gp[a]
            else:
                M.AddElement(a, gp, b) if isv(b) else M.AddElement(a, gp, M.NewConstant(b))
        a, b = sl[i], sl[gi]
        if isv(a):
            M.AddElement(a, gl, b)
        else:
            assert (gl[a] == b) if not isv(b) else True
            if isv(b):
                M.Add(b == gl[a])
    # (B)
    seen = set()
    nB = 0
    for a in range(len(rows)):
        for b in range(a + 1, len(rows)):
            ra, rb = rows[a], rows[b]
            if ra & rb:
                continue
            if frozenset((a, b)) in seen:
                continue
            x, y_ = ra, rb
            for _ in range(3):
                seen.add(frozenset((rid[x], rid[y_])))
                x, y_ = C.gS(x), C.gS(y_)
            es = []
            for ta, tb in [(u[a, ci], u[b, ci]) for ci in cols] + [(sl[a], sl[b])]:
                if not isv(ta) and not isv(tb):
                    if ta == tb:
                        es.append(1)
                    continue
                e = M.NewBoolVar('')
                M.Add(ta == tb).OnlyEnforceIf(e)
                M.Add(ta != tb).OnlyEnforceIf(e.Not())
                es.append(e)
            M.Add(sum(es) == 1)
            nB += 1
    # (L)
    if symbreak and truth is None:
        x0 = min(x for x in range(C.v) if C.g[x] != x)
        vr = [i for i in thr[x0] if isv(sl[i])]
        outs = [j for j, s in enumerate(lsy) if s[0] != 's']
        assert len(vr) == len(outs)
        pos = {}
        for s in outs:
            bs = []
            for idx, i in enumerate(vr):
                bb = M.NewBoolVar('')
                M.Add(sl[i] == s).OnlyEnforceIf(bb)
                M.Add(sl[i] != s).OnlyEnforceIf(bb.Not())
                bs.append((idx, bb))
            M.AddExactlyOne([bb for _, bb in bs])
            pos[s] = sum(idx * bb for idx, bb in bs)
        Fs = [lid[s] for s in lsy if s[0] == 'F']
        for p_, q_ in zip(Fs, Fs[1:]):
            M.Add(pos[p_] < pos[q_])
        no = (n + 1 - C.k) // 3
        for o in range(no):
            s0, s1, s2 = (lid[('O', o, i)] for i in range(3))
            M.Add(pos[s0] < pos[s1]); M.Add(pos[s0] < pos[s2])
            if o + 1 < no:
                M.Add(pos[s0] < pos[lid[('O', o + 1, 0)]])
    if truth is not None:
        for (ri, ci), s in truth.items():
            r = C.rows[ri]
            if Pp in r:
                continue
            i = rid[r]
            if ci == 0:
                val = lid[s]
                t = sl[i]
            else:
                val = pline(s[1]) if s[0] == 's' else pidx[C.rows[s[2]]]
                t = u[i, ci]
            if isv(t):
                M.Add(t == val)
            else:
                assert t == val, ('mismatch', r, ci, s)
    stats = dict(rows=len(rows), nB=nB)
    return M, (u, sl, rows), stats


def validate():
    with contextlib.redirect_stdout(io.StringIO()):
        H, cases = W.hughes_case()
    for (Sp, Sm, P, Lm) in cases[:2]:
        C, truth = W.case_from_plane(H, Sp, Sm, P, Lm)
        M, _, st = build_latin(C, truth=truth)
        s, dt, _ = W.solve(M, 60, 2)
        print(f'Hughes k={C.k}: real data plugged in -> {s} {st}', flush=True)
        for k in (4, 7):
            res = Counter()
            for MQ in W.equivariant_matchings(C.blocks, C.g, C.v, C.Pp, C.Pm):
                C2 = W.Case(9, C.v, C.blocks, C.g, MQ, k)
                M2, _, _ = build_latin(C2)
                s2, dt2, _ = W.solve(M2, 120, 2)
                res[s2] += 1
            print(f'  from scratch k={k}: {dict(res)}', flush=True)


def one(ci, k, mi, to, wk, fn='w26_sym_latin18.jsonl'):
    name, b, g = W.cases18()[ci]
    fx = [x for x in range(26) if g[x] == x]
    MQ = W.equivariant_matchings(b, g, 13, *fx)[mi]
    C = W.Case(18, 13, b, g, MQ, k)
    M, _, st = build_latin(C)
    s, dt, S = W.solve(M, to, wk)
    rec = dict(key=f'{name}|k={k}|MQ={mi}', status=s, time=round(dt, 1), **st)
    print(rec, flush=True)
    with open(os.path.join(HERE, fn), 'a') as f:
        f.write(json.dumps(rec) + '\n')
    return rec


if __name__ == '__main__':
    os.chdir(HERE)
    if sys.argv[1] == 'validate':
        validate()
    elif sys.argv[1] == 'one':
        a = sys.argv[2:]
        one(int(a[0]), int(a[1]), int(a[2]), float(a[3]), int(a[4]), 'w26_sym_latin_one.jsonl')
