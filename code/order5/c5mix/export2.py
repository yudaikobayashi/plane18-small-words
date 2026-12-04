"""export2.py -- write the explicit partial net (F and M points) of level-A lines for rowgen2.cpp.
Format per instance:  B NK NH NP
  bcls[B]
  GB[g][b]  (NH lines)                 block permutation of g = h^a j^c, g = a + p c
  NP lines: 18 blocks of each explicit point (F_0..F_2, M(g))
  3 Rf block ids
usage: python export2.py p levelA.txt out.txt [from to]
"""
import sys
from net import from_rows, parse_levelA, compose, power
p = int(sys.argv[1]); NH = 3 * p
lines = [l for l in open(sys.argv[2]) if l.strip()]
lo = int(sys.argv[4]) if len(sys.argv) > 4 else 0
hi = int(sys.argv[5]) if len(sys.argv) > 5 else len(lines)
with open(sys.argv[3], 'w') as f:
    for n in range(lo, hi):
        s1, s2, phM = parse_levelA(lines[n], p)
        N = from_rows(p, s1, s2, phM, [])
        assert N.check_net()
        f.write('%d %d %d %d\n' % (N.B, max(N.bcls) + 1, NH, N.P))
        f.write(' '.join(map(str, N.bcls)) + '\n')
        for c in range(3):
            for a in range(p):
                f.write(' '.join(map(str, compose(power(N.hb, a), power(N.jb, c)))) + '\n')
        for x in range(N.P):
            f.write(' '.join(map(str, sorted(N.onpt[x]))) + '\n')
        fixb = [b for b in range(N.B) if N.hb[b] == b]
        # Rf_i = j^i Rf_0 with Rf_0 the fixed block in the class of rho's class R_0 (class index 0 in from_rows)
        f.write(' '.join(map(str, fixb)) + '\n')
