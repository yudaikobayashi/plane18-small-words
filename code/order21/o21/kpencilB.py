# Implementation B of the K-level pencil test (independent of kpencil.py / CP-SAT):
# every unknown entry x in [0, U] is unary-encoded, u_k = [x >= k] (u_{k+1} -> u_k), and every product
#   x*y = #{(a,b) : 1<=a<=x, 1<=b<=y} = sum_{a,b} (u_a(x) AND u_b(y)),
# so all conditions (sums, norms, inner products, exact or <=) become plain cardinality constraints -> CNF,
# solved by CaDiCaL 3.0.1 with LRAT (checked by two checkers).  Same conditions as kpencil.py; f=7 and f=1 drivers.
import sys, os, subprocess
from collections import Counter
from pysat.formula import IDPool
from pysat.card import CardEnc, EncType
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from solve7 import run
CHK1 = r'..\ord5\lratcheck.exe'; CHK2 = r'..\o5stage\lrat2.exe'
U = 7   # default bound; entries get individual bounds (see f7_model / f1_model)

class Enc:
    def __init__(s):
        s.pool = IDPool(); s.cls = []; s.andc = {}; s.seen = set()
    def entry(s, name, ub=U):
        u = [s.pool.id((name, k)) for k in range(1, ub + 1)]
        for k in range(ub - 1): s.cls.append([-u[k + 1], u[k]])
        return u
    def AND(s, a, b):
        if a == b: return a
        key = (min(a, b), max(a, b))
        if key not in s.andc:
            z = s.pool.id(('and',) + key); s.andc[key] = z
            s.cls += [[-z, a], [-z, b], [z, -a, -b]]
        return s.andc[key]
    def terms(s, x):          # x: int or unary list -> (const, literal multiset)
        return (x, []) if isinstance(x, int) else (0, list(x))
    def prod(s, x, y):
        if isinstance(x, int) and isinstance(y, int): return x * y, []
        if isinstance(x, int): return 0, list(y) * x
        if isinstance(y, int): return 0, list(x) * y
        if x is y: return 0, [x[max(a, b)] for a in range(len(x)) for b in range(len(x))]
        return 0, [s.AND(x[a], y[b]) for a in range(len(x)) for b in range(len(y))]
    def card(s, const, lits, rhs, how):
        k = rhs - const
        if k < 0: s.cls.append([]); return
        c = Counter(lits)
        key = (how, k, tuple(sorted(c.items())))
        if key in s.seen: return
        s.seen.add(key); exp = []
        for l, w in c.items():
            exp.append(l)
            for t in range(w - 1):
                z = s.pool.id(('cp', l, t)); s.cls += [[-z, l], [z, -l]]; exp.append(z)
        if not exp:
            if k != 0 and how == 'eq': s.cls.append([])
            return
        if k >= len(exp):
            if how == 'eq' and k > len(exp): s.cls.append([])
            elif how == 'eq': s.cls += [[l] for l in exp]
            return
        if how == 'eq': s.cls += CardEnc.equals(exp, k, vpool=s.pool, encoding=EncType.seqcounter).clauses
        else: s.cls += CardEnc.atmost(exp, k, vpool=s.pool, encoding=EncType.seqcounter).clauses
    def lin(s, xs):
        c = 0; L = []
        for x in xs:
            a, l = s.terms(x); c += a; L += l
        return c, L
    def dot(s, xs, ys):
        c = 0; L = []
        for x, y in zip(xs, ys):
            a, l = s.prod(x, y); c += a; L += l
        return c, L

def pencil_cnf(full, nfixed, n1=19, nrm=25, ip=7):
    """full: list of rows (each a list of int or unary entry), the first nfixed rows are known constants
    (their mutual conditions are not re-imposed).  Column 0 = j0 (complete)."""
    E = full.enc
    rows = full.rows; n = len(rows); M = len(rows[0])
    for i in range(nfixed, n):
        c, L = E.lin(rows[i]); E.card(c, L, n1, 'eq')
    for i in range(n):
        for k in range(i, n):
            if k < nfixed: continue
            c, L = E.dot(rows[i], rows[k]); E.card(c, L, nrm if i == k else ip, 'eq')
    cols = [[rows[i][j] for i in range(n)] for j in range(M)]
    for j in range(M):
        for j2 in range(j, M):
            c, L = E.dot(cols[j], cols[j2])
            if j == 0: E.card(c, L, nrm if j2 == 0 else ip, 'eq')
            else: E.card(c, L, nrm if j == j2 else ip, 'le')
        c, L = E.lin(cols[j]); E.card(c, L, n1, 'le')

class Full: pass

def f7_model(Xr):
    from classes7 import NB, F
    E = Enc(); C = [2, 1, 1]
    # bounds (hand, o21.md H7): 2 kappa_0j + kappa_1j + kappa_2j <= 2; column j0: s_b + 2 sigma_0b + sigma_1b + sigma_2b = 7;
    # every entry e of a cycle row satisfies c^2 + e^2 <= 25 -> e <= 4.
    sb = [sum(Xr[i][F + 3 * b] for i in range(7)) for b in range(NB)]
    kap = [[C[r]] + [E.entry(('k', r, j), 1 if r == 0 else 2) for j in range(1, 7)] for r in range(3)]
    trip = [[[E.entry(('t', r, b, k), min(4, (7 - sb[b]) // C[r])) for k in range(3)] for b in range(NB)] for r in range(3)]
    rows = [list(Xr[i]) for i in range(7)]
    for r in range(3):
        for rot in range(3):
            row = list(kap[r])
            for b in range(NB): row += [trip[r][b][(k - rot) % 3] for k in range(3)]
            rows.append(row)
    f = Full(); f.enc = E; f.rows = rows
    pencil_cnf(f, 7); return E

def f1_model():
    NB = 16; E = Enc(); C = [2, 1, 1, 1, 1]
    row0 = [1] + [v for b in range(NB) for v in [(2 if b == 0 else 1 if b < 5 else 0)] * 3]
    sb = [row0[1 + 3 * b] for b in range(NB)]
    trip = [[[E.entry(('t', r, b, k), min(4, (7 - sb[b]) // C[r])) for k in range(3)] for b in range(NB)] for r in range(5)]
    rows = [row0]
    for r in range(5):
        for rot in range(3):
            row = [C[r]]
            for b in range(NB): row += [trip[r][b][(k - rot) % 3] for k in range(3)]
            rows.append(row)
    f = Full(); f.enc = E; f.rows = rows
    pencil_cnf(f, 1); return E

def write(E, fn):
    with open(fn, 'w') as fh:
        fh.write(f'p cnf {E.pool.top} {len(E.cls)}\n')
        for c in E.cls: fh.write(' '.join(map(str, c)) + ' 0\n')

def solve_check(fn, T):
    st, model, dt = run(fn, T, lrat=True); res = [st, f'{dt:.1f}']
    if st == 'UNSAT':
        r1 = subprocess.run([CHK1, fn, fn + '.lrat'], capture_output=True, text=True).stdout.strip()
        r2 = subprocess.run([CHK2, fn, fn + '.lrat'], capture_output=True, text=True).stdout.strip()
        res += [f'lrat_bytes={os.path.getsize(fn + ".lrat")}', 'chk1=' + r1.replace(' ', '_'), 'chk2=' + r2.replace(' ', '_')]
        if 'VERIFIED' in r1 and 'NOT' not in r1 and r2.startswith('VERIFIED'): os.remove(fn + '.lrat')
    elif os.path.exists(fn + '.lrat'): os.remove(fn + '.lrat')
    return res, model

if __name__ == '__main__':
    os.makedirs('kB', exist_ok=True)
    if sys.argv[1] == 'f1':
        E = f1_model(); fn = 'kB/f1.cnf'; write(E, fn)
        res, _ = solve_check(fn, float(sys.argv[2])); print('f1', E.pool.top, len(E.cls), *res, flush=True)
    else:
        from classes7 import load
        C = load(); first, last, T = int(sys.argv[2]), int(sys.argv[3]), float(sys.argv[4])
        donef = 'kB_done.txt'
        for c in range(first, min(last, len(C))):
            done = {int(l.split()[0]) for l in open(donef)} if os.path.exists(donef) else set()
            if c in done: continue
            E = f7_model(C[c]); fn = f'kB/c{c}.cnf'; write(E, fn)
            res, _ = solve_check(fn, T)
            line = ' '.join([str(c), f'vars={E.pool.top}', f'clauses={len(E.cls)}'] + res)
            if res[0] != 'UNKNOWN': os.remove(fn)
            open(donef, 'a').write(line + '\n'); print(line, flush=True)
