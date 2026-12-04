# Positive controls in any characteristic: PG(2,q) as the Singer difference set D = {k : Tr(w^k) = 0} in Z_N,
# tau = +N/7, t = *q.  Same conventions as pgctrl.py.  q = 9 gives a 7:3 whose order-3 element fixes exactly one
# flag (f = 1, the hard case of o21.md).  Writes pg<q>.json.
import sys, json, itertools
from pgctrl import build as _unused  # noqa (keeps the same JSON schema)

def poly_mulmod(a, b, mod, p):
    # a, b: coefficient lists (low degree first), mod monic of degree k
    k = len(mod) - 1; r = [0] * (2 * k)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                if y: r[i + j] = (r[i + j] + x * y) % p
    for d in range(len(r) - 1, k - 1, -1):
        c = r[d]
        if c:
            for i in range(k + 1): r[d - k + i] = (r[d - k + i] - c * mod[i]) % p
    return r[:k]

def field(p, k):
    M = p ** k - 1
    for coeffs in itertools.product(range(p), repeat=k):
        mod = list(coeffs) + [1]
        if mod[0] == 0: continue
        x = [0] * k; x[1 % k] = 1 if k > 1 else x[0]
        pw = [[1] + [0] * (k - 1)]; cur = pw[0]; ok = True
        for e in range(1, M + 1):
            cur = poly_mulmod(cur, x, mod, p); pw.append(cur)
            if cur == pw[0] and e < M: ok = False; break
        if ok and pw[M] == pw[0]: return mod, pw[:M]
    raise Exception

def singer(p, e):
    q = p ** e; N = q * q + q + 1; k = 3 * e
    mod, pw = field(p, k); idx = {tuple(v): i for i, v in enumerate(pw)}
    M = len(pw)
    def powe(i, s): return (i * s) % M      # exponent arithmetic
    # trace to F_q: x + x^q + x^{q^2}; elements as exponents; zero handled by vector sums
    def add(u, v): return [(a + b) % p for a, b in zip(u, v)]
    D = set()
    for i in range(M):
        t = add(add(pw[i], pw[powe(i, q)]), pw[powe(i, q * q)])
        if not any(t): D.add(i % N)
    D = sorted(D); assert len(D) == q + 1
    return q, N, D

def build(p, e):
    q, N, D = singer(p, e); n = q; Dset = set(D)
    diffs = sorted((a - b) % N for a in D for b in D if a != b); assert diffs == list(range(1, N))
    assert sorted(q * d % N for d in D) == D
    P = 7; m = N // P; mult = q % P
    tp = lambda x: q * x % N
    pi = [q * r % m for r in range(m)]
    repr_ = [None] * m
    for r in range(m):
        if repr_[r] is not None: continue
        if pi[r] == r:
            fx = [x for x in range(r, N, m) if tp(x) == x]; assert len(fx) == 1; repr_[r] = fx[0]
        else:
            x = r; c = r
            while repr_[c] is None:
                repr_[c] = x; x = tp(x); c = pi[c]
    pt = lambda j, g: (repr_[j] + g * m) % N
    S = [[sorted(g for g in range(P) if (pt(j, g) - repr_[i]) % N in Dset) for j in range(m)] for i in range(m)]
    K = [[len(S[i][j]) for j in range(m)] for i in range(m)]
    for i in range(m):
        for k in range(m):
            assert sum(K[i][j] * K[k][j] for j in range(m)) == (n + 7 if i == k else 7)
    for i in range(m):
        for j in range(m): assert S[pi[i]][pi[j]] == sorted(mult * x % P for x in S[i][j])
    fixed = [r for r in range(m) if pi[r] == r]
    return dict(q=q, n=n, p=P, mult=mult, m=m, pi=pi, K=K, S=S, fixed=fixed)

if __name__ == '__main__':
    for arg in sys.argv[1:]:
        p, e = map(int, arg.split('^'))
        d = build(p, e); json.dump(d, open(f"pg{d['q']}.json", 'w'))
        print('q', d['q'], 'm', d['m'], 'mult', d['mult'], 'fixed', d['fixed'], 'pi', d['pi'])
        for i in d['fixed']: print('  fixed row', i, d['K'][i])
        j0 = d['fixed'][0]; print('  column j0', [d['K'][i][j0] for i in range(d['m'])])
