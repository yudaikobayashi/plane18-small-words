# Summary of the two implementations over the 49 fixed-row classes.
import re
n = sum(1 for l in open('fa_classes.txt') if l.strip())
A = {int(l.split()[0]): l.split() for l in open('runA_done.txt')}
B = {int(l.split()[0]): l.split() for l in open('runB_done.txt')}
ok = 0
for c in range(n):
    a = A.get(c); b = B.get(c)
    aok = a is not None and a[1] == 'UNSAT' and 's_VERIFIED' in ' '.join(a) and 'chk2=VERIFIED' in ' '.join(a)
    bok = b is not None and b[1].startswith('solutions_0_')
    ok += aok and bok
    if not (aok and bok): print('class', c, 'A', a, 'B', b)
tA = sum(float(A[c][2]) for c in A); tB = sum(float(B[c][2]) for c in B)
print(f'classes {n}: A UNSAT+2xLRAT and B 0 solutions: {ok}; A time {tA:.0f}s, B time {tB:.0f}s')
