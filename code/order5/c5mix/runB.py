"""runB.py -- run c5mix search on the class representatives in chunks; resumable via done_B_p<p>.txt.
usage: python runB.py p reps.txt chunk workers
"""
import sys, os, subprocess
from concurrent.futures import ThreadPoolExecutor
p, reps, chunk, W = int(sys.argv[1]), sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
n = sum(1 for l in open(reps) if l.strip())
os.makedirs('outB', exist_ok=True)
donefn = 'done_B_p%d.txt' % p
done = set(open(donefn).read().split()) if os.path.exists(donefn) else set()
jobs = [(lo, min(n, lo + chunk)) for lo in range(0, n, chunk) if '%d-%d' % (lo, min(n, lo + chunk)) not in done]
def run(j):
    lo, hi = j
    tag = '%d-%d' % (lo, hi)
    with open('outB/p%d_%s.log' % (p, tag), 'w') as f:
        r = subprocess.run(['./c5mix.exe', 'search', str(p), reps, str(lo), str(hi), 'outB/sol_p%d.txt' % p], stdout=f)
    if r.returncode == 0:
        with open(donefn, 'a') as f: f.write(tag + '\n')
    return tag, r.returncode
with ThreadPoolExecutor(W) as ex:
    for tag, rc in ex.map(run, jobs): print(tag, rc, flush=True)
