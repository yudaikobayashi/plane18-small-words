"""Is there an integer 17x17 K (entries 0..4, KK^T = K^T K = 18(I+J)) with rank_3 K = r ?
Stage 1: mod-3 'type' solutions (as tw2_rank19.py: rows x_i in F3^r, columns phi_j, Kbar_ij = phi_j(x_i)),
         enumerated with CP-SAT, deduplicated under GL(r,3) and +-.  Rank of Kbar forced = r (x_i span, phi_j span).
Stage 2: for each type, lift: K = K0 + 3B, K0 in {0,1,2} the residue, B in {0,1} (B=0 where residue 2),
         exact row sums/squares/inner products (rows AND columns).  CP-SAT.
usage: python lowrank.py r [t1] [t2] [maxtypes]
Output: lowrank_r<r>.log (append, resumable via lowrank_r<r>_done.txt)
"""
import sys, itertools, os, json, time
from ortools.sat.python import cp_model
r = int(sys.argv[1]); T1 = float(sys.argv[2]) if len(sys.argv) > 2 else 600
T2 = float(sys.argv[3]) if len(sys.argv) > 3 else 120; MAXT = int(sys.argv[4]) if len(sys.argv) > 4 else 10**9
LOG = f'lowrank_r{r}.log'; DONE = f'lowrank_r{r}_done.txt'; TYPES = f'lowrank_r{r}_types.json'
def log(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); open(LOG, 'a').write(s + '\n')
vecs = [v for v in itertools.product(range(3), repeat=r) if any(v)]
dot = lambda f, v: sum(a * b for a, b in zip(f, v)) % 3
# row/column residue patterns allowed: (#nonzero, #minus) in {(12,0),(12,3),(9,0),(9,3),(9,6),(9,9)}
ALLOWED = {(12, 0), (12, 3), (9, 0), (9, 3), (9, 6), (9, 9)}

def stage1():
    if os.path.exists(TYPES): return json.load(open(TYPES))
    M = cp_model.CpModel()
    n = {v: M.NewIntVar(0, 17, '') for v in vecs}; m = {f: M.NewIntVar(0, 17, '') for f in vecs}
    un = {v: M.NewBoolVar('') for v in vecs}; um = {f: M.NewBoolVar('') for f in vecs}
    for v in vecs:
        M.Add(n[v] >= 1).OnlyEnforceIf(un[v]); M.Add(n[v] == 0).OnlyEnforceIf(un[v].Not())
        M.Add(m[v] >= 1).OnlyEnforceIf(um[v]); M.Add(m[v] == 0).OnlyEnforceIf(um[v].Not())
    M.Add(sum(n.values()) == 17); M.Add(sum(m.values()) == 17)
    def pat(used, cnt, x, mult):
        w = mk(sum(cnt[f] for f in vecs if dot(f, x))); k = mk(sum(cnt[f] for f in vecs if dot(f, x) == 2))
        big = M.NewBoolVar(''); M.Add(mult >= 2).OnlyEnforceIf(big); M.Add(mult <= 1).OnlyEnforceIf(big.Not())
        # repetition rule [hand]: two rows congruent mod 3 have inner product >= 4 n2 + n1 (n_c = #entries of residue c),
        # so only residue patterns (12,0)=(4,3,1^11), (9,0)=(3^3,1^9), (9,3)=(3^2,2^3,1^6) can repeat; (12,0) at most 5 times.
        allowed = [(a, b, 0) for a, b in sorted(ALLOWED)] + [(12, 0, 1), (9, 0, 1), (9, 3, 1)]
        M.AddAllowedAssignments([w, k, big], allowed).OnlyEnforceIf(used)
        M.Add(mult <= 8)  # (12,0): <=5 (4s and 3s distinct), (9,3): <=4, (9,0): triples pairwise meeting once, <=8

    def mk(expr):
        z = M.NewIntVar(0, 17, ''); M.Add(z == expr); return z
    for v in vecs:
        pat(un[v], m, v, n[v]); pat(um[v], n, v, m[v])
    for c in range(r):
        q1 = M.NewIntVar(-40, 40, ''); M.Add(sum(n[v] * v[c] for v in vecs) == 3 * q1)
        q2 = M.NewIntVar(-40, 40, ''); M.Add(sum(m[f] * f[c] for f in vecs) == 3 * q2)
    # Gram: Kbar Kbar^T = 0 and Kbar^T Kbar = 0 mod 3 on used pairs (also diagonal)
    for i, v in enumerate(vecs):
        for w in vecs[i:]:
            q = M.NewIntVar(-300, 300, '')
            M.Add(sum(m[f] * (dot(f, v) * dot(f, w) % 3) for f in vecs) == 3 * q).OnlyEnforceIf([un[v], un[w]])
            q2 = M.NewIntVar(-300, 300, '')
            M.Add(sum(n[x] * (dot(v, x) * dot(w, x) % 3) for x in vecs) == 3 * q2).OnlyEnforceIf([um[v], um[w]])
    # pairwise lower bound [hand]: for distinct used rows x != y, K_x . K_y >= sum over columns of minprod(res_x, res_y)
    # with minprod(1,1)=1, (1,2)=(2,1)=2, (2,2)=4, (0,*)=0 (lifts are 0/3, 1/4, 2);  must be <= 18.  Same for columns.
    MP = {(1, 1): 1, (1, 2): 2, (2, 1): 2, (2, 2): 4}
    for i, v in enumerate(vecs):
        for w in vecs[i + 1:]:
            M.Add(sum(m[f] * MP.get((dot(f, v), dot(f, w)), 0) for f in vecs) <= 18).OnlyEnforceIf([un[v], un[w]])
            M.Add(sum(n[x] * MP.get((dot(v, x), dot(w, x)), 0) for x in vecs) <= 18).OnlyEnforceIf([um[v], um[w]])
    # rank exactly r: used rows span F3^r and used columns span (F3^r)^*: for each hyperplane (nonzero functional g up to sign),
    # some used row x with g(x) != 0; similarly columns.
    seen = set()
    for g in vecs:
        key = min(g, tuple((-a) % 3 for a in g))
        if key in seen: continue
        seen.add(key)
        M.AddBoolOr([un[v] for v in vecs if dot(g, v)]); M.AddBoolOr([um[f] for f in vecs if dot(f, g)])
    # GL symmetry breaking (valid normal form): basis e_1..e_r chosen greedily among the row vectors, each the most
    # frequent row vector outside the span of the previous ones.  Remaining duplicates removed by canonical forms (r=3).
    E = [tuple(1 if t == s_ else 0 for t in range(r)) for s_ in range(r)]
    def span(k):
        sp = set()
        for co in itertools.product(range(3), repeat=k):
            sp.add(tuple(sum(co[t] * E[t][c] for t in range(k)) % 3 for c in range(r)))
        return sp
    for s_ in range(r):
        sp = span(s_)
        M.Add(n[E[s_]] >= 1)
        for v in vecs:
            if v not in sp and v != E[s_]: M.Add(n[E[s_]] >= n[v])
    class CB(cp_model.CpSolverSolutionCallback):
        def __init__(s): super().__init__(); s.sols = []; s.canon = set()
        def on_solution_callback(s):
            nn = {v: s.Value(n[v]) for v in vecs if s.Value(n[v])}; mm = {f: s.Value(m[f]) for f in vecs if s.Value(m[f])}
            c = (tuple(sorted(nn.items())), tuple(sorted(mm.items())))
            if c not in s.canon:
                s.canon.add(c); t_ = [[list(v), k] for v, k in nn.items()] + [None] + [[list(f), k] for f, k in mm.items()]; s.sols.append(t_)
                open(TYPES + 'l', 'a').write(json.dumps(t_) + chr(10))
    cb = CB(); S = cp_model.CpSolver(); S.parameters.max_time_in_seconds = T1; S.parameters.num_workers = 1
    S.parameters.enumerate_all_solutions = True
    st = S.Solve(M, cb)
    log(f'r={r} stage1 status {S.StatusName(st)} wall {S.WallTime():.0f}s  types {len(cb.sols)} (complete={S.StatusName(st)=="OPTIMAL" or S.StatusName(st)=="INFEASIBLE"})')
    json.dump(cb.sols, open(TYPES, 'w')); return cb.sols

def mats():
    out = []
    for A in itertools.product(range(3), repeat=r * r):
        G = [A[i * r:(i + 1) * r] for i in range(r)]
        if rk(G): out.append(G)
    return out
def rk(G):
    import k3lib; return k3lib.rank_mod(G) == r
GL = None
def inv_t(G):  # phi -> phi G^{-1}  equivalently use transpose-inverse; we act x -> G x, phi -> phi∘G^{-1}
    import numpy as np
    from sympy import Matrix
    Mi = Matrix(G).inv_mod(3); return [[int(Mi[i, j]) % 3 for j in range(r)] for i in range(r)]
def canon(nn, mm):
    global GL
    if GL is None:
        GL = [(G, inv_t(G)) for G in mats()]
    best = None
    for G, Gi in GL:
        xs = tuple(sorted((tuple(sum(G[i][k] * v[k] for k in range(r)) % 3 for i in range(r)), c) for v, c in nn.items()))
        # phi as row vector: phi' = phi Gi
        fs = tuple(sorted((tuple(sum(f[k] * Gi[k][j] for k in range(r)) % 3 for j in range(r)), c) for f, c in mm.items()))
        key = (xs, fs)
        if best is None or key < best: best = key
    return best

def stage2(t, idx):
    sep = t.index(None); rows = []; cols = []
    for v, c in t[:sep]: rows += [tuple(v)] * c
    for f, c in t[sep + 1:]: cols += [tuple(f)] * c
    Kb = [[dot(f, v) for f in cols] for v in rows]
    M = cp_model.CpModel(); N = 17
    B = [[M.NewBoolVar('') if Kb[i][j] != 2 else None for j in range(N)] for i in range(N)]
    def ent(i, j): return Kb[i][j] + (3 * B[i][j] if B[i][j] is not None else 0)
    for i in range(N):
        M.Add(sum(ent(i, j) for j in range(N)) == 18); M.Add(sum(ent(j, i) for j in range(N)) == 18)
        # squares: (k0+3b)^2 = k0^2 + (6k0+9) b
        M.Add(sum(Kb[i][j] ** 2 + ((6 * Kb[i][j] + 9) * B[i][j] if B[i][j] is not None else 0) for j in range(N)) == 36)
        M.Add(sum(Kb[j][i] ** 2 + ((6 * Kb[j][i] + 9) * B[j][i] if B[j][i] is not None else 0) for j in range(N)) == 36)
    prod = {}
    def pr(a, b):
        key = (a, b) if a < b else (b, a)
        if key not in prod:
            x = M.NewBoolVar(''); ba = B[a[0]][a[1]]; bb = B[b[0]][b[1]]
            M.AddImplication(x, ba); M.AddImplication(x, bb); M.AddBoolOr([ba.Not(), bb.Not(), x]); prod[key] = x
        return prod[key]
    def ipterm(a, b):
        (i, j), (k, l) = a, b; ka, kb = Kb[i][j], Kb[k][l]; ba, bb = B[i][j], B[k][l]
        e = ka * kb
        if ba is not None: e += 3 * kb * ba
        if bb is not None: e += 3 * ka * bb
        if ba is not None and bb is not None: e += 9 * pr(a, b)
        return e
    for i in range(N):
        for k in range(i + 1, N):
            M.Add(sum(ipterm((i, j), (k, j)) for j in range(N)) == 18)
            M.Add(sum(ipterm((j, i), (j, k)) for j in range(N)) == 18)
    # symmetry: rows with equal residue vectors are interchangeable -> lex order on B rows within equal groups (weak: first diff)
    S = cp_model.CpSolver(); S.parameters.max_time_in_seconds = T2; S.parameters.num_workers = 3
    st = S.Solve(M); name = S.StatusName(st)
    msg = f'type {idx}: {name} {S.WallTime():.1f}s'
    if name in ('OPTIMAL', 'FEASIBLE'):
        K = [[Kb[i][j] + (3 * S.Value(B[i][j]) if B[i][j] is not None else 0) for j in range(N)] for i in range(N)]
        import k3lib; k3lib.check_K(K); msg += ' K=' + ';'.join(''.join(map(str, row)) for row in K) + f' rank3={k3lib.rank_mod(K)}'
    return name, msg

if __name__ == '__main__':
    import psutil; psutil.Process().nice(psutil.IDLE_PRIORITY_CLASS)
    types = stage1()
    done = set(open(DONE).read().split()) if os.path.exists(DONE) else set()
    for idx, t in enumerate(types[:MAXT]):
        if str(idx) in done: continue
        name, msg = stage2(t, idx); log(msg)
        if name in ('OPTIMAL', 'FEASIBLE', 'INFEASIBLE'): open(DONE, 'a').write(f'{idx}\n')
