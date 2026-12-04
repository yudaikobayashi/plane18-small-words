# Hasse-Minkowski test for G-orbit matrices (G = 7:3) of a plane of order n.
# B D_O^{-1} B^T = n D_L^{-1} + J  =>  forms diag(1/|O_j|) and n D_L^{-1} + J are rationally congruent.
# Point and line orbit sizes are the same multiset: f orbits of size 7 and (343-7f)/21 of size 21.
from fractions import Fraction as Fr
import sys

def sqfree(x):
    # x nonzero rational -> squarefree integer representative of x mod squares
    x = Fr(x); num, den = x.numerator * x.denominator, 1
    s = -1 if num < 0 else 1; num = abs(num)
    r = 1; d = 2
    while d * d <= num:
        while num % (d * d) == 0: num //= d * d
        if num % d == 0: r *= d; num //= d
        d += 1
    return s * r * num

def vp(x, p):
    k = 0
    while x % p == 0: x //= p; k += 1
    return k, x

def legendre(a, p):
    a %= p
    if a == 0: return 0
    return 1 if pow(a, (p - 1) // 2, p) == 1 else -1

def hilbert(a, b, p):
    a, b = sqfree(a), sqfree(b)
    if p == -1: return -1 if (a < 0 and b < 0) else 1
    al, u = vp(a, p); be, v = vp(b, p)
    if p != 2:
        e = (p - 1) // 2
        r = (-1) ** (al * be * e) * (legendre(u, p) ** be) * (legendre(v, p) ** al)
        return r
    eps = lambda x: ((x - 1) // 2) % 2
    om = lambda x: ((x * x - 1) // 8) % 2
    return (-1) ** ((eps(u) * eps(v) + al * om(v) + be * om(u)) % 2)

def diag_entries(M):
    # rational Gram-Schmidt (symmetric Gaussian elimination), assumes leading minors nonzero
    n = len(M); A = [[Fr(x) for x in row] for row in M]; d = []
    for k in range(n):
        piv = A[k][k]; assert piv != 0
        d.append(piv)
        for i in range(k + 1, n):
            f = A[i][k] / piv
            for j in range(k, n): A[i][j] -= f * A[k][j]
    return d

def hasse(d, p):
    r = 1
    for i in range(len(d)):
        for j in range(i + 1, len(d)): r *= hilbert(d[i], d[j], p)
    return r

def test(n, sizes):
    m = len(sizes)
    Q1 = [Fr(1, s) for s in sizes]
    M2 = [[Fr(n, sizes[i]) * (i == j) + 1 for j in range(m)] for i in range(m)]
    Q2 = diag_entries(M2)
    d1 = 1; d2 = 1
    for x in Q1: d1 *= x
    for x in Q2: d2 *= x
    primes = [-1, 2, 3, 5, 7, 19] + [q for q in range(11, 400) if all(q % r for r in range(2, q)) and n % q == 0]
    out = {'det_equal_mod_squares': sqfree(d1) == sqfree(d2)}
    for p in sorted(set(primes), key=lambda x: (x != -1, x)):
        out[p] = (hasse(Q1, p), hasse(Q2, p))
    return out

if __name__ == '__main__':
    n = 18
    for f in (1, 7, 13, 19):
        b = (343 - 7 * f) // 21
        print('f', f, test(n, [7] * f + [21] * b))
    # tau alone (49 orbits of 7), sanity: should be consistent if order 7 is not excluded by HM
    print('C7 only', test(n, [7] * 49))
    # controls: PG(2,9) with 7:3 (13 tau-orbits, f=1): sizes 7 + 21*4
    print('PG(2,9) f=1', test(9, [7] + [21] * 4))
    print('PG(2,4)', test(4, [7] * 3))
