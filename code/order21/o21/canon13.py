# Reduce the (B, c) configurations of gram13.out modulo PGL(3,3) (acting on lines and points simultaneously).
import itertools
from ksub13 import pg23
def pts():
    P = []
    for x in range(3):
        for y in range(3):
            for z in range(3):
                v = (x, y, z); f = next((k for k in range(3) if v[k]), None)
                if f is not None and v[f] == 1: P.append(v)
    return P
P = pts(); idx = {v: i for i, v in enumerate(P)}
def norm(v):
    f = next(k for k in range(3) if v[k] % 3); s = pow(v[f], -1, 3) if v[f] % 3 != 1 else 1
    return tuple((x * (2 if v[f] % 3 == 2 else 1)) % 3 for x in v)
def group():
    G = []
    for m in itertools.product(range(3), repeat=9):
        A = [m[0:3], m[3:6], m[6:9]]
        det = (A[0][0]*(A[1][1]*A[2][2]-A[1][2]*A[2][1]) - A[0][1]*(A[1][0]*A[2][2]-A[1][2]*A[2][0]) + A[0][2]*(A[1][0]*A[2][1]-A[1][1]*A[2][0])) % 3
        if det != 1: continue          # SL(3,3) = PGL(3,3) (gcd(3,2) = 1)
        pp = [idx[norm(tuple(sum(A[r][k] * v[k] for k in range(3)) % 3 for r in range(3)))] for v in P]
        # line l = {x : l.x = 0}; image line = {Ax}: l' = l A^{-1}; compute via incidence
        G.append(pp)
    return G
inc = pg23()
def line_perm(pp):
    lp = []
    for l in range(13):
        img = {pp[q] for q in range(13) if inc[l][q]}
        lp.append(next(m for m in range(13) if {q for q in range(13) if inc[m][q]} == img))
    return lp
if __name__ == '__main__':
    G = group(); print('group order', len(G))
    GL = [(pp, line_perm(pp)) for pp in G]
    L = [list(map(int, l.split())) for l in open('gram13.out').readlines()[1:]]
    classes = {}
    for c in L:
        best = None
        for pp, lp in GL:
            d = [-1] * 13
            for i in range(13):
                if c[i] >= 0: d[lp[i]] = pp[c[i]]
            t = tuple(d)
            if best is None or t < best: best = t
        classes.setdefault(best, c)
    print('classes', len(classes))
    with open('sub13_bc_classes.txt', 'w') as f:
        for k in sorted(classes): f.write(' '.join(map(str, k)) + '\n')
