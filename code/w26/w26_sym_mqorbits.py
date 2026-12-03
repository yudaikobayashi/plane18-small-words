"""M_Q choices up to relabelings h = (h+, h-) in Aut(STS+) x Aut(STS-) with h g h^-1 = g (or = g^-1 on both sides,
then the problem for g^-1 = the problem for g since <g> is what matters).  Prints orbit representatives per case."""
import w26_sym_model as W
from w26_sts13 import sts13
from w26_sym_sts import auts


def compose(a, b):  # a after b
    return tuple(a[x] for x in b)


def inv(a):
    r = [0] * len(a)
    for i, x in enumerate(a):
        r[x] = i
    return tuple(r)


def mq_orbit_reps(blocks, g):
    Bp = [sorted(b) for b in blocks if min(b) < 13]
    Bm = [sorted(x - 13 for x in b) for b in blocks if min(b) >= 13]
    Ap, Am = auts([frozenset(b) for b in Bp]), auts([frozenset(b) for b in Bm])
    gp, gm = tuple(g[:13]), tuple(x - 13 for x in g[13:])
    gpi, gmi = inv(gp), inv(gm)
    H = []
    for hp in Ap:
        cp = compose(compose(hp, gp), inv(hp))
        for hm in Am:
            cm = compose(compose(hm, gm), inv(hm))
            if (cp == gp and cm == gm) or (cp == gpi and cm == gmi):
                H.append(tuple(hp) + tuple(x + 13 for x in hm))
    fx = [x for x in range(26) if g[x] == x]
    mqs = W.equivariant_matchings(blocks, g, 13, *fx)
    key = lambda MQ: tuple(sorted(MQ.items()))
    idx = {key(m): i for i, m in enumerate(mqs)}
    seen, reps = set(), []
    for i, m in enumerate(mqs):
        if i in seen:
            continue
        orb = set()
        for h in H:
            hm = {h[x]: h[y] for x, y in m.items()}
            orb.add(idx[key(hm)])
        seen |= orb
        reps.append(i)
    return len(H), reps


if __name__ == '__main__':
    for name, blocks, g in W.cases18():
        nh, reps = mq_orbit_reps(blocks, g)
        print(name, '|H| =', nh, 'M_Q classes:', len(reps), reps)
