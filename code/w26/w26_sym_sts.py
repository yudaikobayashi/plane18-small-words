"""Order-3 automorphisms of the two STS(13) (agents/w26_sym.md).
For each STS(13) and each automorphism g of order 3: fixed points, point orbits, which orbits are blocks,
g-invariant partial parallel classes (orbits of blocks), transversal 3-classes, and g-equivariant data.
"""
import itertools
from collections import Counter
import networkx as nx
from networkx.algorithms import isomorphism as iso
from w26_sts13 import sts13, cliques


def auts(B, v=13):
    G = nx.Graph()
    for i in range(v):
        G.add_node(('p', i), t=0)
    for j, b in enumerate(B):
        G.add_node(('b', j), t=1)
        for x in b:
            G.add_edge(('p', x), ('b', j))
    GM = iso.GraphMatcher(G, G, node_match=lambda a, b: a['t'] == b['t'])
    out = []
    for m in GM.isomorphisms_iter():
        out.append(tuple(m[('p', i)][1] for i in range(v)))
    return out


def order(p):
    k, q = 1, p
    idt = tuple(range(len(p)))
    while q != idt:
        q = tuple(p[x] for x in q)
        k += 1
    return k


def orbits(p):
    seen, res = set(), []
    for x in range(len(p)):
        if x in seen:
            continue
        o = [x]
        y = p[x]
        while y != x:
            o.append(y)
            y = p[y]
        seen |= set(o)
        res.append(tuple(sorted(o)))
    return res


if __name__ == '__main__':
    D = sts13()
    for name, B in D.items():
        A = auts(B)
        o3 = [g for g in A if order(g) == 3]
        print(name, '|Aut| =', len(A), ' order-3 elements:', len(o3))
        Bset = set(B)
        summ = Counter()
        for g in o3:
            orb = orbits(g)
            fix = [o for o in orb if len(o) == 1]
            blk = [o for o in orb if len(o) == 3 and frozenset(o) in Bset]
            # fixed blocks
            fb = [b for b in B if frozenset(g[x] for x in b) == b]
            # invariant partial parallel classes made of block-orbits (no fixed block) of size 3 = transversal triples
            cl, dis = cliques(B)
            inv3 = []
            for c in cl.get(3, []):
                S = frozenset(B[i] for i in c)
                if frozenset(frozenset(g[x] for x in b) for b in S) == S and not any(b in fb for b in S):
                    inv3.append(S)
            # invariant 4-classes
            inv4 = [c for c in cl.get(4, []) if frozenset(frozenset(g[x] for x in B[i]) for i in c) == frozenset(B[i] for i in c)]
            key = (len(fix), len(blk), len(fb), len(inv3), len(inv4))
            summ[key] += 1
        print('   (fixed pts, orbit-blocks, fixed blocks, invariant transversal 3-classes, invariant 4-classes) ->', dict(summ))
        g = o3[0]
        print('   example g orbits', orbits(g))
