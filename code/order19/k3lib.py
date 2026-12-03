"""Helpers for the 17x17 quotient matrix K of an order-19 collineation (antiflag). agents/order19_more.md"""
import itertools
def rank_mod(M, p=3):
    A = [[x % p for x in r] for r in M]; rk = 0; nc = len(A[0])
    for c in range(nc):
        piv = next((i for i in range(rk, len(A)) if A[i][c]), None)
        if piv is None: continue
        A[rk], A[piv] = A[piv], A[rk]; inv = pow(A[rk][c], p - 2, p)
        A[rk] = [x * inv % p for x in A[rk]]
        for i in range(len(A)):
            if i != rk and A[i][c]:
                f = A[i][c]; A[i] = [(x - f * y) % p for x, y in zip(A[i], A[rk])]
        rk += 1
    return rk
def nullspace_mod3(M):
    """basis of {y : M y = 0 mod 3}"""
    A = [[x % 3 for x in r] for r in M]; n = len(A[0]); piv = []; rk = 0
    for c in range(n):
        p = next((i for i in range(rk, len(A)) if A[i][c]), None)
        if p is None: continue
        A[rk], A[p] = A[p], A[rk]; inv = A[rk][c]  # 1 or 2, self-inverse mod 3
        A[rk] = [x * inv % 3 for x in A[rk]]
        for i in range(len(A)):
            if i != rk and A[i][c]:
                f = A[i][c]; A[i] = [(x - f * y) % 3 for x, y in zip(A[i], A[rk])]
        piv.append(c); rk += 1
    free = [c for c in range(n) if c not in piv]; B = []
    for fc in free:
        y = [0] * n; y[fc] = 1
        for i, pc in enumerate(piv): y[pc] = (-A[i][fc]) % 3
        B.append(y)
    return B
def check_K(K, n=18):
    v = len(K)
    for i in range(v):
        for j in range(v):
            s = sum(K[i][t] * K[j][t] for t in range(v)); assert s == n * (1 + (i == j)), (i, j, s)
            s = sum(K[t][i] * K[t][j] for t in range(v)); assert s == n * (1 + (i == j))
    return True
def min_weight_kernel(K, maxw=6):
    """smallest a = wt(y) of nonzero y with K y = 0 mod 3 (searching supports up to maxw); returns (a, example)"""
    v = len(K); cols = [[K[i][j] % 3 for i in range(v)] for j in range(v)]
    for a in range(1, maxw + 1):
        for S in itertools.combinations(range(v), a):
            for sg in itertools.product((1, 2), repeat=a - 1):
                coef = (1,) + sg
                if all(sum(c * cols[j][i] for c, j in zip(coef, S)) % 3 == 0 for i in range(v)):
                    return a, dict(zip(S, coef))
    return None, None
def parse_solutions(path):
    sols = []; cur = None
    for line in open(path):
        line = line.strip()
        if line.startswith('SOLUTION'):
            if cur: sols.append(cur)
            cur = []
        elif cur is not None and line and line[0].isdigit() and len(line) == 17:
            cur.append([int(ch) for ch in line])
    if cur: sols.append(cur)
    return [s for s in sols if len(s) == 17]
