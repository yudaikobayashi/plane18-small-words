# Subplane type: Gram matrix of the 13 fixed-row block vectors (12 blocks) is
#   M_ii = 7 (S1) / 4 (S2),  M_ik = 2 - e_ik - e_ki,  e_ik = [i in B and c(i) on line k].
# 13 vectors in R^12 => M must be singular (and PSD).  Exhaustive over (B, c) up to nothing (DFS with pruning
# on PSD of leading principal submatrices is useless) -> random sampling first, then exact search.
import itertools, random, sys
import numpy as np
from ksub13 import pg23
inc = np.array(pg23())          # inc[line][point]
def gram(c):                    # c[i] = point or -1
    M = np.full((13, 13), 2.0)
    for i in range(13):
        M[i, i] = 4.0 if c[i] >= 0 else 7.0
    for i in range(13):
        if c[i] < 0: continue
        for k in range(13):
            if k != i and inc[k][c[i]]: M[i, k] -= 1; M[k, i] -= 1
    return M
if __name__ == '__main__':
    random.seed(1); best = 1e9; N = int(sys.argv[1])
    for t in range(N):
        b = random.randint(3, 13); B = random.sample(range(13), b)
        pts = list(range(13)); random.shuffle(pts)
        c = [-1] * 13; used = set(); ok = True
        for i in B:
            cand = [q for q in range(13) if not inc[i][q] and q not in used]
            if not cand: ok = False; break
            q = random.choice(cand); c[i] = q; used.add(q)
        if not ok: continue
        ev = np.linalg.eigvalsh(gram(c))[0]
        if ev < best: best = ev; print(t, b, round(ev, 4), c, flush=True)
