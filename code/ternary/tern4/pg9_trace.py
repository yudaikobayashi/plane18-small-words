# Positive control for outres.py: trace of a weight-15 C3^perp word of PG(2,9) (concurrent-lines type).
import itertools, json
exec(open(r'C:\Users\yudai\Documents\plane11-work\code18\agents\tern4\pg9_concurrent.py').read().split('best = {}')[0])
for coef in itertools.product(range(3), repeat=len(B)):
    w = [sum(c * b[i] for c, b in zip(coef, B)) % 3 for i in range(len(supp))]
    if sum(1 for x in w if x) == 15: break
plus = [supp[i] for i in range(len(supp)) if w[i] == 1]; minus = [supp[i] for i in range(len(supp)) if w[i] == 2]
if len(plus) < len(minus): plus, minus = minus, plus
lab = {q: i for i, q in enumerate(plus + minus)}
blocks = sorted(sorted(lab[q] for q in L if q in lab) for L in lines if any(q in lab for q in L))
assert all(len(b) >= 2 for b in blocks)
json.dump({'a': len(plus), 'b': len(minus), 'blocks': blocks}, open('trace_pg9_w15.json', 'w'))
print(len(plus), len(minus), len(blocks))
