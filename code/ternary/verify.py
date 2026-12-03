# Completeness check: for each implementation and class, all 3 slices finished with END,
# number of distinct done row-0 indices == number kept after multipliers, and no solutions.
import os, re
os.chdir(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'run'))
fin = {l.split()[0]: l.strip() for l in open('finished.txt') if l.strip()}
for tag in 'CD':
    for c in range(12):
        kept = None; done = set(); ends = []
        for w in range(3):
            key = f'{tag}_c{c}_w{w}'
            ends.append(key in fin and fin[key].endswith('nsol 0'))
            txt = open(f'{key}.err').read() if os.path.exists(f'{key}.err') else ''
            m = re.findall(r'(?:after multipliers|kept) (\d+)', txt)
            if m: kept = int(m[-1])
            if os.path.exists(f'{key}.done'): done |= {int(x) for x in open(f'{key}.done').read().split()}
        sol = os.path.getsize(f'{tag}_c{c}.sol') if os.path.exists(f'{tag}_c{c}.sol') else 0
        ok = all(ends) and kept == len(done) and sol == 0
        print(tag, c, 'kept', kept, 'done', len(done), 'ends', sum(ends), 'solbytes', sol, 'OK' if ok else 'NG')
