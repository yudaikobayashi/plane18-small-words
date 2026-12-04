# Compare the 60 classes of o21 (sub13_bc_classes.txt, coordinate PG(2,3) of gram13/canon13) with gram13b's 60 classes
# (cyclic model D = {0,1,3,9}).  An isomorphism coordinate -> cyclic is found by backtracking; each o21 class is
# carried over and brought to gram13b's canonical form (least image under the 5616 collineations, same definition).
import os, itertools
HERE = os.path.dirname(os.path.abspath(__file__))
def coord_plane():
    P = []
    for x in range(3):
        for y in range(3):
            for z in range(3):
                v = (x, y, z); f = next((k for k in range(3) if v[k]), None)
                if f is not None and v[f] == 1: P.append(v)
    inc = [[int(sum(a * b for a, b in zip(P[l], P[q])) % 3 == 0) for q in range(13)] for l in range(13)]
    return inc
def cyc_plane():
    D = (0, 1, 3, 9); return [[int((q - h) % 13 in D) for q in range(13)] for h in range(13)]
def lines_of(inc): return [frozenset(q for q in range(13) if inc[l][q]) for l in range(13)]
def isos(incA, incB, first_only=False):
    LA, LB = set(lines_of(incA)), set(lines_of(incB))
    coll = lambda L, a, b, c: any(a in l and b in l and c in l for l in L)
    res = []; p = [None] * 13
    def rec(k, used):
        if k == 13: res.append(list(p)); return first_only
        for x in range(13):
            if x in used: continue
            if all(coll(LA, a, b, k) == coll(LB, p[a], p[b], x) for a in range(k) for b in range(a + 1, k)):
                p[k] = x
                if rec(k + 1, used | {x}): return True
        return False
    rec(0, frozenset()); return res
def line_map(pp, incA, incB):
    LA, LB = lines_of(incA), lines_of(incB)
    return [LB.index(frozenset(pp[q] for q in LA[l])) for l in range(13)]
if __name__ == '__main__':
    A, B = coord_plane(), cyc_plane()
    phi = isos(A, B, True)[0]; phiL = line_map(phi, A, B)
    G = isos(B, B); print('group order (cyclic model)', len(G))
    GL = [(pp, line_map(pp, B, B)) for pp in G]
    def canon(c):
        best = None
        for pp, lp in GL:
            d = [-1] * 13
            for i in range(13):
                if c[i] >= 0: d[lp[i]] = pp[c[i]]
            if best is None or d < best: best = d
        return tuple(best)
    mine = set()
    for l in open(os.path.join(HERE, 'gram13b.out')):
        if l.startswith('CLASS'): mine.add(tuple(map(int, l.split('|')[0].split()[1:])))
    theirs = set()
    for l in open(os.path.join(HERE, '..', 'o21', 'sub13_bc_classes.txt')):
        c = list(map(int, l.split()))
        d = [-1] * 13
        for i in range(13):
            if c[i] >= 0: d[phiL[i]] = phi[c[i]]
        theirs.add(canon(d))
    print('gram13b classes', len(mine), ' o21 classes', len(theirs), ' equal sets:', mine == theirs)
