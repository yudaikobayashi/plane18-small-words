"""orbitsA.py -- classes of level A (M row) under re-reading (net.read_rows), union-find over generator readings.
Every reading result is also checked to lie in the level-A set (closure of the C++ enumeration) and the partial
net is checked against the net axioms.
usage: python orbitsA.py p levelA_p.txt out_reps.txt [workers]
Writes out_reps.txt (one representative level-A line per class, with class size) and orbitsA_p.done.
"""
import sys, os
from multiprocessing import Pool
from net import read_rows, from_rows, parse_levelA

p = int(sys.argv[1]) if __name__ == '__main__' else None


def gens(N, p):
    """generator readings: (m, eps, mu, i0, Ucls, permU, None, ())."""
    # identifiers in from_rows: points F0..2, then M(g) g=0..3p-1 -> index 3+g ; U classes: ('U',g) -> 3+g
    G = []
    ident = (1, 1, 3, 0, 3, (0, 1, 2)[:p - 2])
    G.append(ident)
    if p > 2:
        G.append((2, 1, 3, 0, 3, tuple(range(p - 2))))
    G.append((1, 2, 3, 0, 3, tuple(range(p - 2))))
    G.append((1, 1, 3 + 1, 0, 3, tuple(range(p - 2))))          # mu = h.mu
    G.append((1, 1, 3 + p, 0, 3, tuple(range(p - 2))))          # mu = j.mu
    G.append((1, 1, 3, 1, 3, tuple(range(p - 2))))              # R'_0 = R_1
    G.append((1, 1, 3, 0, 3 + 1, tuple(range(p - 2))))          # base U class U(h)
    G.append((1, 1, 3, 0, 3 + p, tuple(range(p - 2))))          # base U class U(j)
    if p >= 4:
        G.append((1, 1, 3, 0, 3, (1, 0) + tuple(range(2, p - 2))))
        G.append((1, 1, 3, 0, 3, tuple(range(1, p - 2)) + (0,)))
    return G


def work(args):
    lo, hi, fn, p = args
    lines = open(fn).read().split('\n')
    out = []
    for n in range(lo, hi):
        s1, s2, phM = parse_levelA(lines[n], p)
        N = from_rows(p, s1, s2, phM, [])
        ok = N.check_net()
        res = []
        for ch in gens(N, p):
            r = read_rows(N, ch[0], ch[1], ch[2], ch[3], ch[4], ch[5], None, ())
            res.append('%d %d ' % (r[0], r[1]) + ' '.join(map(str, r[2])))
        out.append((n, ok, res))
    return out


if __name__ == '__main__':
    fn, outfn = sys.argv[2], sys.argv[3]
    W = int(sys.argv[4]) if len(sys.argv) > 4 else 1
    lines = [l.strip() for l in open(fn) if l.strip()]
    idx = {l: n for n, l in enumerate(lines)}
    NL = len(lines)
    par = list(range(NL))
    def find(x):
        while par[x] != x:
            par[x] = par[par[x]]; x = par[x]
        return x
    chunk = 2000
    jobs = [(lo, min(NL, lo + chunk), fn, p) for lo in range(0, NL, chunk)]
    bad_axiom = 0; outside = 0; ident_bad = 0
    with Pool(W) as pool:
        for out in pool.imap_unordered(work, jobs):
            for n, ok, res in out:
                if not ok: bad_axiom += 1
                if res[0] != lines[n]: ident_bad += 1
                for r in res:
                    if r not in idx: outside += 1; continue
                    a, b = find(n), find(idx[r])
                    if a != b: par[max(a, b)] = min(a, b)
    cls = {}
    for n in range(NL): cls.setdefault(find(n), []).append(n)
    with open(outfn, 'w') as f:
        for r in sorted(cls):
            f.write('%s\n' % lines[r])
    with open(outfn + '.sizes', 'w') as f:
        for r in sorted(cls):
            f.write('%d %d\n' % (r, len(cls[r])))
    msg = 'p=%d levelA=%d classes=%d axiom_fail=%d reading_outside_levelA=%d identity_mismatch=%d' % (p, NL, len(cls), bad_axiom, outside, ident_bad)
    print(msg)
    open('orbitsA_p%d.done' % p, 'w').write(msg + '\n')
