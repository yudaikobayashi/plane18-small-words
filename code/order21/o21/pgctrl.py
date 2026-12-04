# Positive controls: PG(2,q), q = 4, 16, as the Singer difference set D in Z_N (N = q^2+q+1) with qD = D.
# tau = translation by N/7 (order 7, fixed-point-free), t = multiplication by q (order 3), t tau t^-1 = tau^(q mod 7).
# Build tau-orbits, the representative convention of o21.md (fixed orbit -> t-fixed point, 3-cycles -> t-images),
# K and S, check: KK^T = nI + 7J, S_{rp i, cp j} = mult*S_ij, plane conditions on S.  Writes pg<q>.json.
import sys, json, itertools

def gf_mul(a, b, mod, deg):
    r = 0
    while b:
        if b & 1: r ^= a
        b >>= 1; a <<= 1
        if a >> deg & 1: a ^= mod
    return r

def singer(q):
    # F_{q^3} = F_{2^(3e)}, q = 2^e
    e = q.bit_length() - 1; deg = 3 * e
    N = q * q + q + 1; M = (1 << deg) - 1
    for mod in range(1 << deg, 1 << (deg + 1)):
        if not mod & 1: continue
        # find primitive element 2 (x): order must be M
        x = 1; ok = True
        pw = [1]
        for k in range(1, M + 1):
            x = gf_mul(x, 2, mod, deg); pw.append(x)
            if x == 1 and k < M: ok = False; break
        if ok and pw[M] == 1: break
    def frob(a, k):  # a^(2^k)
        for _ in range(k): a = gf_mul(a, a, mod, deg)
        return a
    def tr(a):  # trace F_{q^3} -> F_q : a + a^q + a^{q^2}
        return a ^ frob(a, e) ^ frob(a, 2 * e)
    D = sorted({k % N for k in range(M) if tr(pw[k]) == 0})
    assert len(D) == q + 1, len(D)
    # make qD = D by translation
    for s in range(N):
        Ds = sorted((d + s) % N for d in D)
        if sorted(q * d % N for d in Ds) == Ds: return N, Ds
    raise Exception('no multiplier-fixed translate')

def build(q):
    N, D = singer(q); n = q; Dset = set(D)
    diffs = sorted((a - b) % N for a in D for b in D if a != b); assert diffs == list(range(1, N))
    p = 7; m = N // p; mult = q % p
    tp = lambda x: q * x % N
    # orbits = residues mod m; t on orbits: r -> q r mod m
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
            assert x == repr_[r]
    pt = lambda j, g: (repr_[j] + g * m) % N   # point (j,g)
    # lines: L_h = D + h, same indexing as points (t(L_h) = L_{q h})
    S = [[sorted(g for g in range(p) if (pt(j, g) - repr_[i]) % N in Dset) for j in range(m)] for i in range(m)]
    K = [[len(S[i][j]) for j in range(m)] for i in range(m)]
    for i in range(m):
        for k in range(m):
            v = sum(K[i][j] * K[k][j] for j in range(m)); assert v == (n + 7 if i == k else 7), (i, k, v)
    for i in range(m):
        for j in range(m):
            assert S[pi[i]][pi[j]] == sorted(mult * x % p for x in S[i][j])
    for i in range(m):
        for k in range(m):
            for h in range(p):
                c = sum(1 for j in range(m) for x in S[i][j] if (x - h) % p in S[k][j])
                assert c == (n + 1 if (i == k and h == 0) else 1)
    fixed = [r for r in range(m) if pi[r] == r]
    return dict(q=q, n=n, p=p, mult=mult, m=m, pi=pi, K=K, S=S, fixed=fixed)

if __name__ == '__main__':
    for q in map(int, sys.argv[1:]):
        d = build(q); json.dump(d, open(f'pg{q}.json', 'w'))
        print('q', q, 'm', d['m'], 'mult', d['mult'], 'fixed orbits', d['fixed'], 'pi', d['pi'])
        for i in d['fixed']: print('  fixed row', i, d['K'][i])
