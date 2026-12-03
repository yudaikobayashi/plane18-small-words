# Positive controls for fixrows.exe on PG(2,q) data: input = the t-fixed rows (or a subset); the true rows
# must be among the solutions (we check count > 0 and that the true phi rows pass via a run restricted to them).
import sys, json, subprocess
for fn in sys.argv[1:]:
    d = json.load(open(fn)); p, mult, K, rp, cp, S = d['p'], d['mult'], d['K'], d['rowperm'], d['colperm'], d['S']
    m = len(K); fr = [i for i in range(m) if rp[i] == i]
    for R in (fr[:1], fr[:3], fr[:5]):
        inp = f"{p} {mult} {m}\n{' '.join(map(str, cp))}\n{len(R)}\n" + '\n'.join(' '.join(map(str, K[i])) for i in R) + '\n'
        r = subprocess.run(['./fixrows.exe', '100'], input=inp, capture_output=True, text=True)
        print(fn, 'rows', R, r.stdout.strip(), '|', r.stderr.strip().replace('\n', '; '))
