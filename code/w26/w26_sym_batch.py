"""resumable batch for w26_sym_latin: python w26_sym_batch.py part(0|1) timeout workers
runs (case, k, MQ-class representative) jobs with index % 2 == part; skips keys already in w26_sym_latin18.jsonl"""
import sys, os, json
import w26_sym_latin as WL
import w26_sym_model as W
from w26_sym_mqorbits import mq_orbit_reps
part, to, wk = int(sys.argv[1]), float(sys.argv[2]), int(sys.argv[3])
fn = os.path.join(WL.HERE, 'w26_sym_latin18.jsonl')
done = set(json.loads(l)['key'] for l in open(fn)) if os.path.exists(fn) else set()
jobs = []
for ci, (name, b, g) in enumerate(W.cases18()):
    reps = mq_orbit_reps(b, g)[1]
    for mi in reps[:int(os.environ.get('NMQ', '1'))]:
        for k in (13, 7):
            jobs.append((ci, k, mi, f'{name}|k={k}|MQ={mi}'))
for j, (ci, k, mi, key) in enumerate(jobs):
    if j % 2 != part or key in done:
        continue
    WL.one(ci, k, mi, to, wk)
