# Decode fa7 classes (fa7_classes_cpp.txt) into K rows for the fixed rows (7 x 49) of the f=7 flag case.
# Column order: 0 = j0 (orbit of P), 1..6 other fixed point orbits, 7+3b+r (b = 0..13, r = 0..2) column 3-cycles,
# cp: 7+3b+r -> 7+3b+(r+1)%3.  Rows: 0 = i0 (orbit of l), 1..6 other fixed lines through P.
NB = 14; F = 7; M = F + 3 * NB
cp = list(range(F)) + [F + 3 * b + (r + 1) % 3 for b in range(NB) for r in range(3)]
def decode(line):
    v = list(map(int, line.split()))
    keys = v[:6]; cols = [v[6 + 2 * b] * 65536 + v[7 + 2 * b] for b in range(NB)]
    dig = []
    for c in cols:
        d = []
        for _ in range(7): d.append(c % 4); c //= 4
        dig.append(d[::-1])           # [a0, r1..r6]
    types = [k // 1000 for k in keys]
    rows = [[0] * M for _ in range(7)]
    for j in range(F): rows[0][j] = 1
    nb = 0
    for r in range(1, 7):
        rows[r][0] = 1
        if types[r - 1] == 1: nb += 1; rows[r][nb] = 3
    for b in range(NB):
        for r in range(7):
            for k in range(3): rows[r][F + 3 * b + k] = dig[b][r]
    # sanity: row sums 19, squares 25, products 7
    for r in range(7):
        assert sum(rows[r]) == 19 and sum(x * x for x in rows[r]) == 25, (r, rows[r])
        for s in range(r):
            assert sum(x * y for x, y in zip(rows[r], rows[s])) == 7
    return rows
def load(fn='fa7_classes_cpp.txt'):
    return [decode(l) for l in open(fn) if l.strip()]
if __name__ == '__main__':
    C = load(); print(len(C), 'classes decoded, all row checks passed')
