# Independent numpy/sympy check of K_rank4.txt
import numpy as np, sympy
K = np.array([[int(c) for c in r] for r in open(r'C:\Users\yudai\Documents\plane11-work\code18\agents\coll2\K_rank4.txt').read().strip().split(';')])
I = np.eye(17, dtype=int); J = np.ones((17, 17), dtype=int)
print('shape', K.shape, 'min', K.min(), 'max', K.max())
print('row sums', set(K.sum(1)), 'col sums', set(K.sum(0)))
print('KK^T ok', (K @ K.T == 18 * (I + J)).all(), 'K^TK ok', (K.T @ K == 18 * (I + J)).all())
def rk(A, p):
    return sympy.Matrix(A.tolist()).rank(iszerofunc=lambda x: x % p == 0) if False else int(sympy.GF(p) and sympy.polys.matrices.DomainMatrix.from_Matrix(sympy.Matrix(A.tolist())).convert_to(sympy.GF(p)).rank())
print('rank_3', rk(K, 3), 'rank_2', rk(K, 2), 'det', sympy.Matrix(K.tolist()).det(), '= 2^9*3^18?', 2**9 * 3**18)
from collections import Counter
print('row types', Counter(tuple(sorted(r, reverse=True)) for r in K))
print('col types', Counter(tuple(sorted(r, reverse=True)) for r in K.T))
