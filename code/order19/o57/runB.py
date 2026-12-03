# Implementation B (fixrows.exe) on the 49 fixed-row classes. Resumable (runB_done.txt).
import os, subprocess, time
cls = [l.strip() for l in open('fa_classes.txt') if l.strip()]
cp = [0, 1, 2, 3, 4] + [5 + 3 * (j // 3) + (j % 3 + 1) % 3 for j in range(12)]   # t = +1 inside each triple
donef = 'runB_done.txt'
done = {int(l.split()[0]) for l in open(donef)} if os.path.exists(donef) else set()
import sys
lo, hi = (int(sys.argv[1]), int(sys.argv[2])) if len(sys.argv) > 2 else (0, len(cls))
for c, line in enumerate(cls):
    if not (lo <= c < hi): continue
    done = {int(l.split()[0]) for l in open(donef)} if os.path.exists(donef) else set()
    if c in done: continue
    rows = []
    for tok in line.split():
        f, a = tok.split(':'); row = [int(x) for x in f]
        for x in a: row += [int(x)] * 3
        rows.append(row)
    inp = '19 7 17\n' + ' '.join(map(str, cp)) + '\n5\n' + '\n'.join(' '.join(map(str, r)) for r in rows) + '\n'
    t0 = time.time(); r = subprocess.run(['./fixrows.exe'], input=inp, capture_output=True, text=True)
    res = f"{c} {r.stdout.strip().replace(' ', '_')} {time.time() - t0:.1f} " + r.stderr.strip().split('\n')[-1].replace(' ', '_')
    open(donef, 'a').write(res + '\n'); print(res, flush=True)
