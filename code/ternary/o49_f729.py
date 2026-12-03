"""F729 = F3[x]/(Phi7) check (agents/order49_rank.md §2): for PG(2,9) with H = C7 (13 orbits), T = 1,
N = (nu(block_ij)) over F729 has rank r, N N^* = 0 and N^* N = 0 where ^* = transpose + Frobenius z -> z^27,
and for K_ij = 1 blocks  nu * nu^27 = 1  (zeta^27 = zeta^-1).  Also the norm of nu(x) equals sum_d a_d zeta^d."""
import sys, os
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from o49_quot import singer_D, plane_quotients
# F729 elements: tuples of 6 coeffs mod Phi7 = 1+x+...+x^6
def red(v):  # v: list len 7 (coeffs of 1..x^6 in Z[C7]) -> mod Phi7: subtract v6 * Phi7
    return tuple((v[i] - v[6]) % 3 for i in range(6))
def mul(a, b):
    r = [0] * 7
    for i in range(6):
        for j in range(6):
            r[(i + j) % 7] += a[i] * b[j]   # x^7 = 1 in quotient F3[C7] -> then reduce mod Phi7
    return red(r)
def add(a, b): return tuple((x + y) % 3 for x, y in zip(a, b))
def neg(a): return tuple((-x) % 3 for x in a)
ZERO = (0,) * 6; ONE = (1, 0, 0, 0, 0, 0)
def pw(a, e):
    r = ONE
    while e:
        if e & 1: r = mul(r, a)
        a = mul(a, a); e >>= 1
    return r
def inv(a): return pw(a, 727)
def conj(a): return pw(a, 27)
def nu(block): return red(list(block))
def rank(Mt):
    M = [list(r) for r in Mt]; rk = 0; R = len(M); C = len(M[0])
    for c in range(C):
        piv = next((r for r in range(rk, R) if M[r][c] != ZERO), None)
        if piv is None: continue
        M[rk], M[piv] = M[piv], M[rk]
        iv = inv(M[rk][c])
        M[rk] = [mul(iv, z) for z in M[rk]]
        for r in range(R):
            if r != rk and M[r][c] != ZERO:
                f = M[r][c]
                M[r] = [add(z, neg(mul(f, w))) for z, w in zip(M[r], M[rk])]
        rk += 1
    return rk
zeta = (0, 1, 0, 0, 0, 0)
assert conj(zeta) == pw(zeta, 6)
D, N = singer_D(9, 3, 2)
K, M = plane_quotients(D, N, 7, 1)
k = len(K)
Nm = [[nu(M[i][j]) for j in range(k)] for i in range(k)]
r = rank(Nm)
NNs = all(
    __import__('functools').reduce(add, [mul(Nm[i][j], conj(Nm[i2][j])) for j in range(k)], ZERO) == ZERO
    for i in range(k) for i2 in range(k))
NsN = all(
    __import__('functools').reduce(add, [mul(conj(Nm[i][j]), Nm[i][j2]) for i in range(k)], ZERO) == ZERO
    for j in range(k) for j2 in range(k))
unit1 = all(mul(Nm[i][j], conj(Nm[i][j])) == ONE for i in range(k) for j in range(k) if K[i][j] == 1)
def acorr_norm(b):
    a = [sum(b[c] * b[(c + d) % 7] for c in range(7)) for d in range(7)]
    return red(a)
normok = all(mul(Nm[i][j], conj(Nm[i][j])) == acorr_norm(M[i][j]) for i in range(k) for j in range(k))
msg = f'PG(2,9) H=C7: rank_F729 N = {r} (expected 5 from o49_verify), NN*=0: {NNs}, N*N=0: {NsN}, K=1 blocks have norm 1: {unit1}, norm = sum a_d zeta^d: {normok}'
print(msg)
open(os.path.join(HERE, 'o49_verify.log'), 'a').write(msg + '\n')
