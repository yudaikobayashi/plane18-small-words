"""Checks for agents/order49_rank.md on PG(2,9) (3 | n): semiregular H <= Singer group, T <= H, Q = H/T cyclic of order m.
For each F3-irreducible factor f of x^m - 1 (Galois class Gamma of characters of Q):
  r_Gamma * deg f = rank_3( B_T composed with the projection onto the f-isotypic part ),
  and checks  rank_3(B_T) = sum_Gamma deg(f) r_Gamma,  r_1 = rank_3(K),  isotropy bounds (r <= k/2 if self-dual,
  r_Gamma + r_Gammabar <= k otherwise), and 'r_Gamma = 0  <=>  every block is killed by the projection'.
"""
import sys, os, itertools
import numpy as np
import sympy
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from o49_quot import singer_D
from tw_brauer import rank3

def T_orbit_matrix(D, N, h, t):
    k = N // h; m = h // t
    # T-orbits of points: x mod (N/t); index (j, u mod m) where x = j + k*u
    idx = lambda x: (x % k) * m + (((x - x % k) // k) % h) % m
    B = np.zeros((k * m, k * m), int)
    for i in range(k):
        for s in range(m):
            line = (i + k * s) % N  # line D + line, T-orbit rep
            for d in D:
                B[i * m + s, idx((d + line) % N)] += 1
    return B, k, m

def factors(m):
    x = sympy.symbols('x')
    fl = sympy.Poly(x ** m - 1, x, modulus=3).factor_list()[1]
    return x, [f for f, e in fl]

def proj_matrix(m, poly_coeffs):
    P = np.zeros((m, m), int)
    for e, c in enumerate(poly_coeffs):
        for a in range(m):
            P[a, (a + e) % m] += c
    return P % 3

out = open(os.path.join(HERE, 'o49_verify.log'), 'a')
def say(s):
    print(s, flush=True); out.write(s + '\n'); out.flush()
allok = True
for (q, p, e) in [(9, 3, 2)]:
    D, N = singer_D(q, p, e)
    for h in [d for d in range(2, N + 1) if N % d == 0 and d % 3]:
        for t in [d for d in range(1, h) if h % d == 0]:
            B, k, m = T_orbit_matrix(D, N, h, t)
            assert (B @ B.T == q * np.eye(k * m, dtype=int) + t).all()
            cT = rank3(B % 3)
            KB, _, _ = T_orbit_matrix(D, N, h, h)
            cH = rank3(KB % 3)
            x, fs = factors(m)
            tot = 0; rs = {}
            for f in fs:
                g = sympy.Poly(sympy.quo(x ** m - 1, f.as_expr(), modulus=3), x, modulus=3)
                co = [int(c) % 3 for c in reversed(g.all_coeffs())]
                P = np.kron(np.eye(k, dtype=int), proj_matrix(m, co))
                rr = rank3((B @ P) % 3); deg = f.degree()
                assert rr % deg == 0
                r = rr // deg; tot += rr
                killed = not ((B @ P) % 3).any()
                rs[str(f.as_expr())] = (deg, r, killed)
                if (r == 0) != killed: allok = False
            ok = (tot == cT) and rs[[s for s in rs if rs[s][0] == 1 and 'x - 1' in s or s == 'x + 2'][0]][1] == cH if False else (tot == cT)
            # trivial class = factor x-1 (= x+2 mod 3)
            triv = [v for s, v in rs.items() if sympy.Poly(sympy.sympify(s), x, modulus=3).eval(1) % 3 == 0 and v[0] == 1][0]
            ok = ok and triv[1] == cH
            # isotropy bound (3 | q): self-dual classes r <= k/2, else r + rbar <= k
            for f in fs:
                if f.degree() == 1: continue
                rev = sympy.Poly(list(reversed(f.all_coeffs())), x, modulus=3).monic()
                r = rs[str(f.as_expr())][1]
                if rev == f.monic():
                    ok = ok and 2 * r <= k
                else:
                    ok = ok and r + rs[str(rev.as_expr())][1] <= k
            allok &= ok
            say(f'PG(2,{q}) H=C{h} T=C{t} k={k} m={m}: c_H={cH} c_T={cT} classes(deg,r,killed)={list(rs.values())} {"OK" if ok else "FAIL"}')
say('ALL OK' if allok else 'SOMETHING FAILED')
