# Spot check of gram13.cpp: (1) every listed configuration has PSD Gram of rank <= 12 (numpy);
# (2) random configurations with c(0) = first point off line 0 that are NOT listed must fail (completeness spot check).
import random, numpy as np
from gram13 import gram, inc
L = [tuple(map(int, l.split())) for l in open('gram13.out').readlines()[1:]]
S = set(L); bad = 0
for c in L:
    ev = np.linalg.eigvalsh(gram(list(c)))
    if ev[0] < -1e-9 or sum(abs(ev) > 1e-9) > 12: bad += 1
print('listed', len(L), 'failing', bad)
q0 = next(q for q in range(13) if not inc[0][q]); random.seed(7); hit = miss = 0; tried = 0
while tried < 300000:
    c = [-1] * 13; c[0] = q0; used = {q0}
    for i in range(1, 13):
        if random.random() < 0.5: continue
        cand = [q for q in range(13) if not inc[i][q] and q not in used]
        if cand: q = random.choice(cand); c[i] = q; used.add(q)
    tried += 1
    ev = np.linalg.eigvalsh(gram(c)); ok = ev[0] > -1e-9 and sum(abs(ev) > 1e-9) <= 12
    if ok: hit += 1; miss += tuple(c) not in S
print('random', tried, 'PSD&rank<=12', hit, 'not in list', miss)
