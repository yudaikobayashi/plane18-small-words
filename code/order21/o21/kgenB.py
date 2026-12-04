# Generic K-level test, unary CNF (implementation B style, see kpencilB.py) + CaDiCaL/LRAT.
# A cell is an int constant, a unary entry (list of literals, value = number of true ones, order-encoded),
# or None (unknown, not modelled).  Exactness rule (sound): a row sum/norm is exact iff all its cells are modelled;
# the inner product of rows i,k is exact iff in every column at least one of the two cells is the constant 0 or both
# are modelled; otherwise it is an upper bound over the columns where both are modelled.  Same for columns.
# Targets: sum n+1, norm n+7 (= n + |orbit|), inner product 7.
import os
from kpencilB import Enc
def build(E, cells, n=18, extra_eq=()):
    Rn = len(cells); Cn = len(cells[0])
    def mod(x): return x is not None
    def zero(x): return isinstance(x, int) and x == 0
    def line_constraints(vecs):
        L = len(vecs); m = len(vecs[0])
        for i in range(L):
            v = vecs[i]
            if all(zero(x) for x in v): continue
            full = all(mod(x) for x in v)
            c, lits = E.lin([x for x in v if mod(x)]); E.card(c, lits, n + 1, 'eq' if full else 'le')
            for k in range(i, L):
                w = vecs[k]
                ex = all((mod(a) and mod(b)) or zero(a) or zero(b) for a, b in zip(v, w))
                pairs = [(a, b) for a, b in zip(v, w) if mod(a) and mod(b) and not zero(a) and not zero(b)]
                if not pairs and not ex: continue
                c, lits = E.dot([a for a, b in pairs], [b for a, b in pairs])
                E.card(c, lits, n + 7 if i == k else 7, 'eq' if ex else 'le')
    line_constraints(cells)
    line_constraints([[cells[i][j] for i in range(Rn)] for j in range(Cn)])
