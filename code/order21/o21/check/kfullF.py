# Task 2, implementation F (written independently of o21's kpencilB/kgenB and of pysat):
# full K-level system with ONE-HOT cells and a self-written clipped TOTALIZER per constraint.
#  * one unknown per <t>-orbit of cells (K[pr i][pc j] = K[i][j]); value v in 0..ub, booleans z[v][a] = [v = a]
#    (a = 1..ub, at most one true, value 0 if none);
#  * every row/column sum (= n+1), norm (= n+7) and inner product (= 7) is a sum of LEAVES; a leaf takes the value
#    w_k when its k-th literal is true (at most one true): x -> (z_a, a), x^2 -> (z_a, a^2), c*x -> (z_a, c a),
#    x*y -> (z_a(x) AND z_b(y), a b);
#  * a leaf is turned into order outputs o_s = [leaf >= s] (s = 1..min(max, k+1)), leaves are merged by a balanced
#    totalizer clipped at k+1; root: o_k (if exact) and NOT o_{k+1};
#  * constraints are deduplicated by their leaf multiset (rows in the same t-orbit give identical constraints).
# Solved by CaDiCaL (LRAT, --vivify=false) with two LRAT checkers; SAT models are decoded and re-checked in
# plain integer arithmetic (check_K).
import sys, os, subprocess, time, json
from collections import Counter
HERE = os.path.dirname(os.path.abspath(__file__))
CAD = r'C:\Users\yudai\.elan\toolchains\leanprover--lean4---v4.37.0-rc1\bin\cadical.exe'
CHK1 = os.path.join(HERE, '..', 'ord5', 'lratcheck.exe'); CHK2 = os.path.join(HERE, '..', 'o5stage', 'lrat2.exe')

class CNF:
    def __init__(s): s.nv = 0; s.cl = []; s.andc = {}
    def new(s): s.nv += 1; return s.nv
    def AND(s, a, b):
        k = (min(a, b), max(a, b))
        if k not in s.andc:
            z = s.new(); s.andc[k] = z; s.cl += [[-z, a], [-z, b], [z, -a, -b]]
        return s.andc[k]
    def leaf(s, alts, cap):
        """alts: list of (lit, w>0), at most one lit true.  Returns order outputs [o_1..o_r], r = min(max w, cap)."""
        mx = max(w for _, w in alts); r = min(mx, cap); out = []
        for t in range(1, r + 1):
            hit = [l for l, w in alts if w >= t]
            if len(hit) == 1: out.append(hit[0]); continue
            o = s.new(); out.append(o)
            for l in hit: s.cl.append([-l, o])
            s.cl.append([-o] + hit)
        return out, mx
    def merge(s, A, B, cap):
        (a, ma), (b, mb) = A, B
        mx = ma + mb; r = min(mx, cap); o = [s.new() for _ in range(r)]
        p, q = len(a), len(b)
        for i in range(p + 1):
            for j in range(q + 1):
                if i + j >= 1:   # a_i AND b_j -> o_{min(i+j, r)}
                    c = [o[min(i + j, r) - 1]]
                    if i: c.append(-a[i - 1])
                    if j: c.append(-b[j - 1])
                    s.cl.append(c)
                if i + j + 1 <= r:   # NOT a_{i+1} AND NOT b_{j+1} -> NOT o_{i+j+1}
                    c = [-o[i + j]]
                    if i < p: c.append(a[i])
                    elif ma > p: continue      # a clipped: a_{i+1} unknown
                    if j < q: c.append(b[j])
                    elif mb > q: continue
                    s.cl.append(c)
        return o, mx
    def constraint(s, leaves, k, exact):
        """leaves: list of alts; constraint sum == k (exact) or <= k."""
        if k < 0: s.cl.append([]); return
        nodes = [s.leaf(L, k + 1) for L in leaves if L]
        if not nodes:
            if exact and k != 0: s.cl.append([])
            return
        while len(nodes) > 1:
            nxt = [s.merge(nodes[i], nodes[i + 1], k + 1) for i in range(0, len(nodes) - 1, 2)]
            if len(nodes) % 2: nxt.append(nodes[-1])
            nodes = nxt
        o, mx = nodes[0]
        if exact:
            if mx < k: s.cl.append([]); return
            if k >= 1: s.cl.append([o[k - 1]])
        if len(o) >= k + 1: s.cl.append([-o[k]])

class Model:
    def __init__(s, n, pr, pc, known, ub=3, modelled=None):
        # modelled(i, j) -> False: the cell is not modelled (None); a line constraint containing such a cell is
        # relaxed (sound): sums/products become '<=' over the modelled part unless the other factor is the known 0.
        s.n = n; m = len(pr); s.m = m; s.F = CNF(); s.rep = {}; s.val = {}; s.z = {}
        for i in range(m):
            for j in range(m):
                if (i, j) in s.rep: continue
                orb = []; a, b = i, j
                while (a, b) not in orb: orb.append((a, b)); a, b = pr[a], pc[b]
                for c in orb: s.rep[c] = (i, j)
                kv = {known[c] for c in orb if c in known}
                if len(kv) > 1: raise ValueError('inconsistent known values')
                if kv: s.val[(i, j)] = kv.pop()
                elif modelled is not None and not modelled(i, j): s.val[(i, j)] = None
                else:
                    u = ub(i, j) if callable(ub) else ub
                    zs = [s.F.new() for _ in range(u)]; s.z[(i, j)] = zs
                    for x in range(u):
                        for y in range(x + 1, u): s.F.cl.append([-zs[x], -zs[y]])
                    if u == 0: s.val[(i, j)] = 0; del s.z[(i, j)]
        s.seen = set()
        cell = lambda i, j: s.rep[(i, j)]
        rows = [[cell(i, j) for j in range(m)] for i in range(m)]
        cols = [[cell(i, j) for i in range(m)] for j in range(m)]
        for vecs in (rows, cols):
            for i in range(m):
                s.lin(vecs[i], n + 1)
                for k in range(i, m): s.quad(vecs[i], vecs[k], n + 7 if i == k else 7)
    def lin(s, v, tgt):
        const = 0; leaves = []; ex = True
        for c in v:
            if c in s.val:
                if s.val[c] is None: ex = False
                else: const += s.val[c]
            else: leaves.append(('L', c))
        if not leaves and not ex: return
        s.emit(const, leaves, tgt, ex)
    def quad(s, v, w, tgt):
        const = 0; leaves = []; ex = True
        for c, d in zip(v, w):
            if s.val.get(c, 1) is None or s.val.get(d, 1) is None:
                if s.val.get(c, 1) != 0 and s.val.get(d, 1) != 0: ex = False
                continue
            kc, kd = c in s.val, d in s.val
            if kc and kd: const += s.val[c] * s.val[d]
            elif kc or kd:
                cst, var = (s.val[c], d) if kc else (s.val[d], c)
                if cst: leaves.append(('C', cst, var))
            elif c == d: leaves.append(('S', c))
            else: leaves.append(('P',) + tuple(sorted((c, d))))
        if not leaves and not ex: return
        s.emit(const, leaves, tgt, ex)
    def emit(s, const, leaves, tgt, ex=True):
        key = (tgt - const, ex, tuple(sorted(Counter(leaves).items())))
        if key in s.seen: return
        s.seen.add(key); F = s.F; alts = []
        for L in leaves:
            if L[0] == 'L': alts.append([(z, a + 1) for a, z in enumerate(s.z[L[1]])])
            elif L[0] == 'C': alts.append([(z, L[1] * (a + 1)) for a, z in enumerate(s.z[L[2]])])
            elif L[0] == 'S': alts.append([(z, (a + 1) ** 2) for a, z in enumerate(s.z[L[1]])])
            else:
                zx, zy = s.z[L[1]], s.z[L[2]]
                alts.append([(F.AND(zx[a], zy[b]), (a + 1) * (b + 1)) for a in range(len(zx)) for b in range(len(zy))])
        F.constraint(alts, tgt - const, ex)
    def write(s, fn):
        with open(fn, 'w') as f:
            f.write(f'p cnf {s.F.nv} {len(s.F.cl)}\n')
            for c in s.F.cl: f.write(' '.join(map(str, c)) + ' 0\n')
    def decode(s, lits):
        K = [[0] * s.m for _ in range(s.m)]
        for i in range(s.m):
            for j in range(s.m):
                r = s.rep[(i, j)]
                if r in s.val: K[i][j] = s.val[r]
                else: K[i][j] = sum(a + 1 for a, z in enumerate(s.z[r]) if z in lits)
        return K

def check_K(K, n):
    m = len(K)
    for M in (K, [list(c) for c in zip(*K)]):
        for i in range(m):
            if sum(M[i]) != n + 1: return False
            for k in range(m):
                if sum(a * b for a, b in zip(M[i], M[k])) != (n + 7 if i == k else 7): return False
    return True

def solve(model, tag, T, check=True, want_model=False):
    fn = os.path.join(HERE, 'tmp', f'kfF_{tag}.cnf'); model.write(fn)
    args = [CAD, '-q', '--lrat=true', '--binary=false', '--vivify=false', fn, fn + '.lrat'] if check else [CAD, '-q', fn]
    t0 = time.time(); pr = subprocess.Popen(args, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    try: out, _ = pr.communicate(timeout=T)
    except subprocess.TimeoutExpired: pr.kill(); out, _ = pr.communicate(); out = ''
    dt = time.time() - t0; st = 'UNKNOWN'; lits = set()
    for l in out.splitlines():
        if l.startswith('s '): st = {'s SATISFIABLE': 'SAT', 's UNSATISFIABLE': 'UNSAT'}.get(l.strip(), 'UNKNOWN')
        if l.startswith('v '): lits |= {int(v) for v in l[2:].split() if int(v) > 0}
    extra = f' vars={model.F.nv} clauses={len(model.F.cl)}'; K = None
    if st == 'UNSAT' and check:
        sz = os.path.getsize(fn + '.lrat')
        r1 = subprocess.run([CHK1, fn, fn + '.lrat'], capture_output=True, text=True).stdout.strip()
        r2 = subprocess.run([CHK2, fn, fn + '.lrat'], capture_output=True, text=True).stdout.strip()
        ok1 = 'VERIFIED' in r1 and 'NOT' not in r1; ok2 = r2.startswith('VERIFIED')
        extra += f' lrat={sz} chk1={"OK" if ok1 else r1.replace(" ", "_")} chk2={"OK" if ok2 else r2.replace(" ", "_")}'
    if st == 'SAT':
        K = model.decode(lits)
        if any(x is None for r in K for x in r): extra += ' model_check=partial-model'
        else: extra += f' model_check={"OK" if check_K(K, model.n) else "FAIL"}'
    for f in (fn, fn + '.lrat'):
        if os.path.exists(f): os.remove(f)
    return (st, dt, extra, K) if want_model else (st, dt, extra)
