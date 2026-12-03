# independent python count of canonical row-0 candidates: python row0count.py infile
import sys, itertools
L = open(sys.argv[1]).read().split(); m, n, t, cap = map(int, L[:4]); K0 = [int(c) for c in L[4]]
def blocks(s):
    return [v for v in itertools.product(range(cap + 1), repeat=7) if sum(v) == s and sum(x * (x - 1) for x in v) <= t - 1]
canon = lambda v: min(tuple(v[(c + r) % 7] for c in range(7)) for r in range(7))
cb = {s: sorted({canon(v) for v in blocks(s)}) for s in set(K0)}
ac = lambda v: [sum(v[c] * v[(c + d) % 7] for c in range(7)) for d in range(7)]
acs = {s: [ac(v) for v in cb[s]] for s in cb}
cnt = 0
def rec(j, acc):
    global cnt
    if j == m:
        if acc == [t + n] + [t] * 6: cnt += 1
        return
    for a in acs[K0[j]]:
        na = [x + y for x, y in zip(acc, a)]
        if na[0] <= t + n and all(x <= t for x in na[1:]): rec(j + 1, na)
rec(0, [0] * 7); print('row0 canonical count', cnt, {s: len(cb[s]) for s in cb})
