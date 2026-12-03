# Runs all parts (impl C on K, impl D on K^T; 12 classes; W=3 slices) with at most 3 concurrent processes.
# Resumable: parts listed in run/finished.txt are skipped; each part resumes from its done file.
import subprocess, os, time
here = os.path.dirname(os.path.abspath(__file__)); os.chdir(here); os.makedirs('run', exist_ok=True)
jobs = [('o49c.exe', 'q7in_o18_', 'C', c, w) for c in range(12) for w in range(3)] + \
       [('o49d.exe', 'q7inT_o18_', 'D', c, w) for c in range(12) for w in range(3)]
def finished():
    if not os.path.exists('run/finished.txt'): return set()
    return {l.split()[0] for l in open('run/finished.txt') if l.strip()}
running = []
fin = finished()
queue = [j for j in jobs if f'{j[2]}_c{j[3]}_w{j[4]}' not in fin]
while queue or running:
    for p, key in running[:]:
        if p.poll() is not None:
            out = p.stdout.read()
            if 'END' in out:
                with open('run/finished.txt', 'a') as f: f.write(key + ' ' + out.strip() + '\n')
            running.remove((p, key))
    while queue and len(running) < 3:
        exe, pre, tag, c, w = queue.pop(0); key = f'{tag}_c{c}_w{w}'
        err = open(f'run/{key}.err', 'a')
        p = subprocess.Popen([os.path.join(here, exe), f'../coll3/{pre}{c}.txt', '3', '3', str(w), f'run/{key}.done', f'run/{tag}_c{c}.sol', '1000'],
                             stderr=err, stdout=subprocess.PIPE, text=True, creationflags=0x00004000)
        running.append((p, key))
    time.sleep(5)
open('run/ALL_DONE', 'w').write('done\n')
