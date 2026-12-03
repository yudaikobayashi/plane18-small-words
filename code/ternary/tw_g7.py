"""7-groups acting on a plane of order 18 and the ternary space W = C^perp/E (agents/ternary_W.md).

H = group of order 7, 49 or 343 (all 7-elements are fixed-point-free, so H is semiregular on the 343 points,
k_K = 343/|K| orbits for every subgroup K).  W is a semisimple F3[H]-module with invariant form,
W = W^H  (+)  sum_O j_O M_O   (M_O irreducible nontrivial, O = Galois(3)-orbit of complex irreducibles).
All M_O are self-dual of unitary type over D_O = F3(chi) with [D_O:F3] = 2b, b odd, so a K-fixed part
contributes 2 * j_O * m_K(O) to the Witt class, m_K(O) = <chi|_K, 1_K>.
Constraints (hand, verified on known planes by tw_coprime.py):
  [W^K] = k_K - 1  (mod 4)         ->  sum_O j_O m_K(O) == (k_K - k_H)/2  (mod 2)
  dim W^K = k_K + 1 - 2 c_K, c_K = rank_3(C^K) >= cmin(K)
      cmin = 2 when 'every line meets every K-orbit in == const (mod 3)' is impossible (|K| = 7), else 1
  dim W^H = w0 even, w0 >= 2 if k_H - 1 == 2 (mod 4)
Output: feasibility and the possible values of e1 = dim W (e0 = (344 - e1)/2) for each group.
"""
import itertools, cmath, math, sys, os, ctypes
from ortools.sat.python import cp_model
try:
    ctypes.windll.kernel32.SetPriorityClass(ctypes.windll.kernel32.GetCurrentProcess(), 0x40)
except Exception:
    pass

def zeta(m, e):
    return cmath.exp(2j * math.pi * e / m)

def abelian(mods):
    els = list(itertools.product(*[range(a) for a in mods]))
    mul = lambda x, y: tuple((a + b) % m for a, b, m in zip(x, y, mods))
    L = math.lcm(*mods)
    chars = []  # (degree, function, galois-key)
    for u in itertools.product(*[range(a) for a in mods]):
        f = (lambda u: lambda x: zeta(L, sum(ui * xi * (L // m) for ui, xi, m in zip(u, x, mods))))(u)
        chars.append(('lin', u, f))
    def gal(key):
        return tuple((3 * a) % m for a, m in zip(key, mods))
    return els, mul, chars, gal

def heis_plus():
    els = list(itertools.product(range(7), repeat=3))
    mul = lambda x, y: ((x[0] + y[0]) % 7, (x[1] + y[1]) % 7, (x[2] + y[2] + x[0] * y[1]) % 7)
    chars = []
    for u, v in itertools.product(range(7), repeat=2):
        chars.append(('lin', (u, v), (lambda u, v: lambda x: zeta(7, u * x[0] + v * x[1]))(u, v)))
    for psi in range(1, 7):
        chars.append(('deg7', psi, (lambda psi: lambda x: 7 * zeta(7, psi * x[2]) if x[0] == 0 and x[1] == 0 else 0)(psi)))
    gal = lambda key: tuple((3 * a) % 7 for a in key) if isinstance(key, tuple) else (3 * key) % 7
    return els, mul, chars, gal

def heis_minus():
    els = list(itertools.product(range(49), range(7)))  # x^i y^j
    p8 = [pow(8, j, 49) for j in range(7)]
    mul = lambda a, b: ((a[0] + b[0] * p8[a[1]]) % 49, (a[1] + b[1]) % 7)
    chars = []
    for u, v in itertools.product(range(7), repeat=2):
        chars.append(('lin', (u, v), (lambda u, v: lambda x: zeta(7, u * (x[0] % 7) + v * x[1]))(u, v)))
    for psi in range(1, 7):
        chars.append(('deg7', psi, (lambda psi: lambda x: 7 * zeta(7, psi * (x[0] // 7)) if x[0] % 7 == 0 and x[1] == 0 else 0)(psi)))
    gal = lambda key: tuple((3 * a) % 7 for a in key) if isinstance(key, tuple) else (3 * key) % 7
    return els, mul, chars, gal

def check_group(els, mul):
    e = els[0]
    assert all(mul(e, x) == x for x in els)
    import random
    for _ in range(2000):
        a, b, c = random.choice(els), random.choice(els), random.choice(els)
        assert mul(mul(a, b), c) == mul(a, mul(b, c))

def subgroups(els, mul):
    e = els[0]
    def closure(gens):
        S = {e}; frontier = [e]
        while frontier:
            new = []
            for x in frontier:
                for g in gens:
                    y = mul(x, g)
                    if y not in S:
                        S.add(y); new.append(y)
            frontier = new
        return frozenset(S)
    subs = {frozenset([e])}
    cyc = {closure([g]) for g in els}
    subs |= cyc
    cl = list(cyc)
    for a in cl:
        for b in cl:
            subs.add(closure(list(a) + list(b)) if len(a) * len(b) <= 343 else None)
    subs.discard(None)
    return [s for s in subs]

def analyse(name, els, mul, chars, gal, out):
    check_group(els, mul)
    nH = len(els)
    subs = subgroups(els, mul)
    # galois orbits
    keys = {c[1]: c for c in chars}
    seen, orbs = set(), []
    for c in chars:
        k = c[1]
        if k in seen: continue
        o = []; x = k
        while x not in o:
            o.append(x); x = gal(x)
        seen |= set(o); orbs.append(o)
    triv = [o for o in orbs if all(abs(keys[o[0]][2](g) - 1) < 1e-9 for g in els)]
    assert len(triv) == 1
    orbs = [o for o in orbs if o is not triv[0]]
    info = []
    for o in orbs:
        f = keys[o[0]][2]
        deg = round(abs(f(els[0])))
        dim = deg * len(o)
        assert len(o) % 2 == 0 and (len(o) // 2) % 2 == 1  # unitary type, b odd
        mK = {}
        for K in subs:
            s = sum(f(g) for g in K) / len(K)
            assert abs(s - round(s.real)) < 1e-6
            mK[K] = round(s.real)
        info.append((o, dim, mK))
    kH = 343 // nH
    m = cp_model.CpModel()
    j = [m.NewIntVar(0, 400, f'j{i}') for i in range(len(info))]
    w0 = m.NewIntVar(0, 400, 'w0')
    m.Add(w0 == 2 * m.NewIntVar(0, 200, 'w0h'))
    if (kH - 1) % 4 == 2:
        m.Add(w0 >= 2)
    m.Add(w0 <= kH + 1 - 2)
    for K in subs:
        kK = 343 // len(K)
        par = ((kK - kH) % 4) // 2
        t = m.NewIntVar(0, 10000, '')
        m.Add(sum(ji * inf[2][K] for ji, inf in zip(j, info)) == 2 * t + par)
        cmin = 2 if len(K) == 7 else 1  # |K| = 7: 49 orbits cannot all meet every line
        if len(K) == 1:
            cmin = 2  # e0 >= 2 (trivial);  with Bruen-Ott e0 >= 78
        m.Add(w0 + sum(ji * inf[2][K] * len(inf[0]) for ji, inf in zip(j, info))
              <= kK + 1 - 2 * cmin)
    e1 = w0 + sum(ji * inf[1] for ji, inf in zip(j, info))
    res = []
    for sense in ('min', 'max'):
        mm = m.Clone() if hasattr(m, 'Clone') else m
        if sense == 'min': mm.Minimize(e1)
        else: mm.Maximize(e1)
        s = cp_model.CpSolver(); s.parameters.num_workers = 2; s.parameters.max_time_in_seconds = 120
        st = s.Solve(mm)
        res.append((sense, s.StatusName(st), s.Value(e1) if st in (cp_model.OPTIMAL, cp_model.FEASIBLE) else None,
                    [s.Value(x) for x in j] if st in (cp_model.OPTIMAL, cp_model.FEASIBLE) else None,
                    s.Value(w0) if st in (cp_model.OPTIMAL, cp_model.FEASIBLE) else None))
    msg = (f"{name}: |H|={nH}, subgroups {len(subs)}, nontrivial irreducibles (dim) {[i[1] for i in info]} | "
           + ' ; '.join(f"{a}: {b} e1={c} j={d} w0={w}" + (f" -> e0<={(344 - c)//2}" if c is not None and a == 'min' else '') for a, b, c, d, w in res))
    print(msg, flush=True); out.write(msg + '\n'); out.flush()

if __name__ == '__main__' and 'sanity' not in sys.argv:
    out = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'tw_g7.log'), 'w')
    groups = [('C7', abelian((7,))), ('C49', abelian((49,))), ('C7xC7', abelian((7, 7))),
              ('C343', abelian((343,))), ('C49xC7', abelian((49, 7))), ('C7^3', abelian((7, 7, 7))),
              ('7^{1+2}_+ (exp 7)', heis_plus()), ('7^{1+2}_- (exp 49)', heis_minus())]
    for nm, g in groups:
        analyse(nm, *g, out)
    out.close()


def sanity_cyclic(m_, N, n, fixed, out):
    """Same constraint system for a cyclic point-regular group C_m (m = N) of a known plane of order n (3 | n),
    with the actual values dim W^K fixed (fixed: dict |K| -> dim W^K, measured by tw_coprime.py).
    Non-self-dual Galois orbits come in dual pairs (hyperbolic, class 0)."""
    divs = [d for d in range(1, m_ + 1) if m_ % d == 0]
    orbs, seen = [], set()
    for u in range(1, m_):
        if u in seen: continue
        o = []; x = u
        while x not in o:
            o.append(x); x = (3 * x) % m_
        seen |= set(o); orbs.append(o)
    WN = (N - 1) % 4  # [W] = [<1>^(N-1)]
    mdl = cp_model.CpModel()
    j = [mdl.NewIntVar(0, 400, '') for _ in orbs]
    selfdual = [((-o[0]) % m_) in o for o in orbs]
    for i, o in enumerate(orbs):
        if not selfdual[i]:
            k2 = next(t for t, o2 in enumerate(orbs) if ((-o[0]) % m_) in o2)
            mdl.Add(j[i] == j[k2])
        else:
            assert len(o) % 2 == 0 and (len(o) // 2) % 2 == 1
    for K in divs:  # subgroup of order K = multiples of m_/K
        kK = N // K
        # chi_u trivial on subgroup of order K  <=>  K | u*?  subgroup = <m_/K>, chi_u(m_/K) = 1 iff K | u
        mK = [1 if all((x % K) == 0 for x in o) else 0 for o in orbs]
        clsK = (kK * (1 if K % 3 == 1 else 3) - 1) % 4
        t = mdl.NewIntVar(0, 10000, '')
        sd = [ji * mk for ji, mk, s in zip(j, mK, selfdual) if s]
        mdl.Add(sum(sd) == 2 * t + clsK // 2) if sd else None
        if not sd:
            assert clsK == 0, (K, clsK)
        dimK = sum(ji * mk * len(o) for ji, mk, o in zip(j, mK, orbs))
        if K in fixed:
            mdl.Add(dimK == fixed[K])
    st = cp_model.CpSolver().Solve(mdl)
    msg = f"sanity C{m_} (plane order {n}), fixed dims {fixed}: {cp_model.CpSolver().StatusName(st) if False else ['UNKNOWN','MODEL_INVALID','FEASIBLE','INFEASIBLE','OPTIMAL'][st]}"
    print(msg); out.write(msg + '\n')


if __name__ == '__main__' and 'sanity' in sys.argv:
    out = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'tw_g7.log'), 'a')
    sanity_cyclic(91, 91, 9, {1: 18, 7: 0, 13: 6, 91: 0}, out)
    sanity_cyclic(757, 757, 27, {1: 324, 757: 0}, out)
    sanity_cyclic(91, 91, 9, {1: 18, 7: 0, 13: 0, 91: 0}, out)   # deliberately wrong value -> should be INFEASIBLE
    out.close()
