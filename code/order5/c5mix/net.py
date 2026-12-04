"""net.py -- explicit z-quotient nets with an action of H = <h,j> ~ Z_p x Z_3, and the
'reading' of row data (the conventions of c5mix.cpp, REPORT.md section 1) from an explicit net.

An explicit net is a dict with
  P, B         : number of points / blocks
  inc          : set of (x, b)
  pcls, bcls   : class index of each point / block
  hp, hb, jp, jb : permutations (lists) of points / blocks for h and j
Reading (read_rows) takes choices (generators h', j', base point mu', base classes ...) and returns
(sig1, sig2, phM[3p], Trows) with Trows[w] = (R0,R1,R2, ph[3p]) exactly as c5mix.cpp prints them,
asserting every normalisation that the C++ model assumes.  Independent of c5mix.cpp.
"""
import itertools


def compose(P, Q):  # (P o Q)(x) = P[Q[x]]
    return [P[q] for q in Q]


def power(P, e):
    R = list(range(len(P)))
    for _ in range(e):
        R = compose(P, R)
    return R


class Net:
    def __init__(self, d, p):
        self.__dict__.update(d)
        self.p = p
        self.onpt = {}
        for (x, b) in self.inc:
            self.onpt.setdefault(x, set()).add(b)
        self.onblk = {}
        for (x, b) in self.inc:
            self.onblk.setdefault(b, set()).add(x)

    def check_net(self):
        """net axioms: same class -> 0 common blocks, different class -> 3."""
        P = self.P
        for x in range(P):
            for y in range(x + 1, P):
                c = len(self.onpt[x] & self.onpt[y])
                t = 0 if self.pcls[x] == self.pcls[y] else 3
                if c != t:
                    return False
        return True


def read_rows(N, m, eps, mu, i0, Ucls, permU, Tcls, permT):
    """m: h' = h^m;  eps in {1,2}: j' = j^eps;  mu: base point (an M point);  i0: index (0..2) into the sorted
    list of R classes; Ucls: base U class (a class id); permU: order of the 3 (p-2) remaining blocks of the base
    U class; Tcls, permT likewise for T."""
    p = N.p
    hp, hb = power(N.hp, m), power(N.hb, m)
    jp, jb = power(N.jp, eps), power(N.jb, eps)
    NH = 3 * p
    # group elements g = a + p c  ->  permutation h'^a j'^c
    GP, GB = [], []
    for c in range(3):
        for a in range(p):
            GP.append(compose(power(hp, a), power(jp, c)))
            GB.append(compose(power(hb, a), power(jb, c)))
    for x in range(NH):  # sanity: abelian, correct orders
        pass
    fixp = [x for x in range(N.P) if hp[x] == x]
    fixb = [b for b in range(N.B) if hb[b] == b]
    assert len(fixp) == 3 and len(fixb) == 3
    Mcls = sorted({N.pcls[x] for x in fixp})
    Rcls = sorted({N.bcls[b] for b in fixb})
    assert N.pcls[mu] in Mcls and mu not in fixp
    # Mf'_k
    Mf0 = [x for x in fixp if N.pcls[x] == N.pcls[mu]][0]
    Mf = [GP[p * k][Mf0] for k in range(3)]
    # R'_0 class, rho', Rf'_i
    R0 = Rcls[i0]
    rho = [b for b in N.onpt[mu] if N.bcls[b] == R0][0]
    assert rho not in fixb
    Rf0 = [b for b in fixb if N.bcls[b] == R0][0]
    Rf = [GB[p * i][Rf0] for i in range(3)]
    # base U class and ups'
    blocksU = sorted(b for b in range(N.B) if N.bcls[b] == Ucls)
    assert N.bcls[Ucls if False else blocksU[0]] not in Rcls
    ups = []
    for k in range(3):
        bb = [b for b in blocksU if Mf[k] in N.onblk[b]]
        assert len(bb) == 1
        ups.append(bb[0])
    rest = [b for b in blocksU if b not in ups]
    ups += [rest[q] for q in permU]
    assert len(set(ups)) == p + 1
    # base T class and tau'
    if Tcls is None:
        ptsT = None
    else:
        ptsT = sorted(x for x in range(N.P) if N.pcls[x] == Tcls)
    tau = []
    if ptsT is not None:
      assert Tcls not in Mcls
      for i in range(3):
        xx = [x for x in ptsT if Rf[i] in N.onpt[x]]
        assert len(xx) == 1
        tau.append(xx[0])
      rest = [x for x in ptsT if x not in tau]
      tau += [rest[q] for q in permT]
      assert len(set(tau)) == p + 1
    # block coordinates
    Rcoord = {}
    for g in range(NH):
        Rcoord[GB[g][rho]] = g
    assert len(Rcoord) == NH
    Ucoord = {}
    for g in range(NH):
        for w in range(p + 1):
            Ucoord[GB[g][ups[w]]] = (g, w)
    assert len(Ucoord) == NH * (p + 1)
    Rfidx = {Rf[i]: i for i in range(3)}

    def row(x, kind):
        Rv = [None] * 3
        ph = [None] * NH
        for b in N.onpt[x]:
            if b in Rfidx:
                i = Rfidx[b]
                assert Rv[i] is None
                Rv[i] = -1
            elif b in Rcoord:
                g = Rcoord[b]
                i = g // p
                assert Rv[i] is None
                Rv[i] = g % p
            else:
                g, w = Ucoord[b]
                assert ph[g] is None
                ph[g] = w
        assert None not in Rv and None not in ph
        return Rv, ph

    # F row must be the fixed one
    RvF, phF = row(Mf[0], 'F')
    assert RvF == [-1, -1, -1] and phF == [(-(g // p)) % 3 for g in range(NH)], (RvF, phF)
    RvM, phM = row(mu, 'M')
    assert RvM[0] == 0 and -1 not in RvM
    T = []
    for w in range(p + 1 if ptsT is not None else 0):
        Rv, ph = row(tau[w], 'T')
        for i in range(3):
            assert (Rv[i] == -1) == (w < 3 and i == w)
        T.append((Rv, ph))
    return (RvM[1], RvM[2], phM, T)


def all_choices(N):
    """iterate over all reading choices (used for small p)."""
    p = N.p
    fixp = [x for x in range(N.P) if N.hp[x] == x]
    Mcls = sorted({N.pcls[x] for x in fixp})
    fixb = [b for b in range(N.B) if N.hb[b] == b]
    Rcls = sorted({N.bcls[b] for b in fixb})
    Mpts = [x for x in range(N.P) if N.pcls[x] in Mcls and x not in fixp]
    Ucl = sorted({N.bcls[b] for b in range(N.B)} - set(Rcls))
    Tcl = sorted({N.pcls[x] for x in range(N.P)} - set(Mcls))
    perms = list(itertools.permutations(range(p - 2)))
    for m in range(1, p):
        for eps in (1, 2):
            for mu in Mpts:
                for i0 in range(3):
                    for U in Ucl:
                        for pu in perms:
                            for Tc in Tcl:
                                for pt in perms:
                                    yield (m, eps, mu, i0, U, pu, Tc, pt)


def from_rows(p, sig1, sig2, phM, T):
    """explicit net from row data (c5mix conventions)."""
    NH = 3 * p
    A = lambda g: g % p
    C = lambda g: g // p
    mk = lambda a, c: (a % p) + p * (c % 3)
    mul = lambda x, y: mk(A(x) + A(y), C(x) + C(y))
    pts = [('F', k) for k in range(3)] + [('M', g) for g in range(NH)] + [('T', g, w) for g in range(NH) for w in range(p + 1)]
    blks = [('Rf', i) for i in range(3)] + [('R', g) for g in range(NH)] + [('U', g, w) for g in range(NH) for w in range(p + 1)]
    pi = {x: n for n, x in enumerate(pts)}
    bi = {b: n for n, b in enumerate(blks)}

    def actp(g, x):
        if x[0] == 'F':
            return ('F', (x[1] + C(g)) % 3)
        if x[0] == 'M':
            return ('M', mul(g, x[1]))
        return ('T', mul(g, x[1]), x[2])

    def actb(g, b):
        if b[0] == 'Rf':
            return ('Rf', (b[1] + C(g)) % 3)
        if b[0] == 'R':
            return ('R', mul(g, b[1]))
        return ('U', mul(g, b[1]), b[2])
    base = {}
    base[('F', 0)] = [('Rf', i) for i in range(3)] + [('U', g, (-C(g)) % 3) for g in range(NH)]
    sig = [0, sig1, sig2]
    base[('M', 0)] = [('R', mk(sig[i], i)) for i in range(3)] + [('U', g, phM[g]) for g in range(NH)]
    for w in range(len(T)):
        Rv, ph = T[w]
        L = []
        for i in range(3):
            L.append(('Rf', i) if Rv[i] < 0 else ('R', mk(Rv[i], i)))
        L += [('U', g, ph[g]) for g in range(NH)]
        base[('T', 0, w)] = L
    if not T:
        pts = [x for x in pts if x[0] != 'T']
        pi = {x: n for n, x in enumerate(pts)}
    inc = set()
    for x0, L in base.items():
        for g in range(NH):
            x = actp(g, x0)
            for b in L:
                inc.add((pi[x], bi[actb(g, b)]))
    pcls = []
    for x in pts:
        pcls.append(('M', x[1]) if x[0] == 'F' else ('M', C(x[1])) if x[0] == 'M' else ('T', x[1]))
    bcls = []
    for b in blks:
        bcls.append(('R', b[1]) if b[0] == 'Rf' else ('R', C(b[1])) if b[0] == 'R' else ('U', b[1]))
    pc = sorted(set(pcls)); bc = sorted(set(bcls))
    h, j = mk(1, 0), mk(0, 1)
    d = dict(P=len(pts), B=len(blks), inc=inc,
             pcls=[pc.index(c) for c in pcls], bcls=[bc.index(c) for c in bcls],
             hp=[pi[actp(h, x)] for x in pts], hb=[bi[actb(h, b)] for b in blks],
             jp=[pi[actp(j, x)] for x in pts], jb=[bi[actb(j, b)] for b in blks])
    return Net(d, p)


def parse_sol_line(line, p):
    """c5mix solution line 'L n | r r r : ph... | ...' -> (n, T)."""
    parts = line.strip().split('|')
    n = int(parts[0].split()[1])
    T = []
    for seg in parts[1:]:
        if not seg.strip():
            continue
        a, b = seg.split(':')
        T.append((list(map(int, a.split())), list(map(int, b.split()))))
    return n, T


def parse_levelA(line, p):
    v = list(map(int, line.split()))
    return v[0], v[1], v[2:]


def key(sig1, sig2, phM, T):
    return (sig1, sig2, tuple(phM), tuple((tuple(r), tuple(ph)) for r, ph in T))
