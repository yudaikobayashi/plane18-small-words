"""compare.py -- per-class comparison of implementation 1 (outB/*.log, c5mix search) and implementation 2
(out2/log_*.txt, rowgen2): solutions, and candidate counts.  impl2's type w<3 forces Rf_w only in class R_w and
its free type allows Rf anywhere, so the expected relations are  W2[w] >= W1[w] (w<3) and
free2 >= W1[3] + (rows of W1[0..2]); equality is reported.
"""
import re, glob
one = {}
for fn in glob.glob('outB/p5_*.log'):
    for l in open(fn):
        m = re.match(r'line (\d+): W (\d+) (\d+) (\d+) (\d+) gnodes \d+ sol (\d+)', l)
        if m: one[int(m.group(1))] = tuple(map(int, m.groups()[1:]))
two = {}
for k in range(6):
    for l in open('out2/log_%d.txt' % k):
        m = re.match(r'inst (\d+): W (\d+) (\d+) (\d+) free (\d+) nodes \d+ sol (\d+)', l)
        if m: two[12 * k + int(m.group(1))] = tuple(map(int, m.groups()[1:]))
print('classes impl1', len(one), 'impl2', len(two))
eqW = eqF = 0; sol1 = sol2 = 0
for n in sorted(one):
    a, b = one[n], two[n]
    sol1 += a[4]; sol2 += b[4]
    if a[:3] == b[:3]: eqW += 1
    if b[3] == a[3] + a[0] + a[1] + a[2]: eqF += 1
    else: print('class', n, 'impl1', a, 'impl2', b)
print('solutions impl1', sol1, 'impl2', sol2, '| W(w<3) equal in', eqW, '| free2 = W1[3]+W1[0..2] in', eqF)
