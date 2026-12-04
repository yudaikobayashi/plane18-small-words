# Driver for implementation B (fixrows7.exe).  usage:
#   runB.py pg <q> [cap]          control: fixed rows of PG(2,q) (pgctrl json)
#   runB.py f7 first last [cap]   f=7 fixed-row classes (resumable: runB7_done.txt)
import sys, json, subprocess, os, time
EXE = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'fixrows7.exe')
def solve(cp, rows, cap=1, timeout=None):
    inp = f"{len(cp)}\n{' '.join(map(str, cp))}\n{len(rows)}\n" + '\n'.join(' '.join(map(str, r)) for r in rows) + '\n'
    t0 = time.time(); r = subprocess.run([EXE, str(cap)], input=inp, capture_output=True, text=True, timeout=timeout)
    return r.stdout.strip(), time.time() - t0
if __name__ == '__main__':
    if sys.argv[1] == 'pg':
        q = int(sys.argv[2]); cap = int(sys.argv[3]) if len(sys.argv) > 3 else 1
        d = json.load(open(f'pg{q}.json'))
        print('PG', q, solve(d['pi'], [d['K'][i] for i in d['fixed']], cap))
    elif sys.argv[1] == 'f7':
        from classes7 import load, cp
        C = load(); first, last = int(sys.argv[2]), int(sys.argv[3]); cap = int(sys.argv[4]) if len(sys.argv) > 4 else 1
        for c in range(first, min(last, len(C))):
            out, dt = solve(cp, C[c], cap); print(c, out, round(dt, 1), flush=True)
