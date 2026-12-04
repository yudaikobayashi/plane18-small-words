"""runall.py -- run ind.exe solve on all stage-A lines in chunks; resumable (done_all.txt)."""
import sys, os, subprocess
from concurrent.futures import ThreadPoolExecutor
p, fn, chunk, W = 5, sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
n = sum(1 for l in open(fn) if l.strip())
os.makedirs('all', exist_ok=True)
done = set(open('done_all.txt').read().split()) if os.path.exists('done_all.txt') else set()
jobs = [(lo, min(n, lo + chunk)) for lo in range(0, n, chunk) if '%d-%d' % (lo, min(n, lo + chunk)) not in done]
def run(j):
    lo, hi = j; tag = '%d-%d' % (lo, hi)
    r = subprocess.run(['./ind.exe', 'solve', str(p), fn, str(lo), str(hi), 'all/r_%s.txt' % tag])
    ok = r.returncode == 0 and open('all/r_%s.txt' % tag).read().rstrip().split('\n')[-1].startswith('DONE')
    if ok:
        with open('done_all.txt', 'a') as f: f.write(tag + '\n')
    return tag, r.returncode, ok
with ThreadPoolExecutor(W) as ex:
    for res in ex.map(run, jobs): print(*res, flush=True)
