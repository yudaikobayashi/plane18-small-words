# Negative control for outres.py: the (18,12) configuration (three concurrent 6-point lines + 12-point line,
# (3,0)-lines from the cyclic Latin square of order 6).  The outside test at the 12-point line must fail (Tarry).
import json
l = [list(range(6 * i, 6 * i + 6)) for i in range(3)]; m = list(range(18, 30))
B = [l[0], l[1], l[2], m] + [[i, 6 + j, 12 + (i + j) % 6] for i in range(6) for j in range(6)] + [[p, q] for p in range(18) for q in m]
json.dump({'a': 18, 'b': 12, 'blocks': B}, open('trace_neg_18_12.json', 'w'))
