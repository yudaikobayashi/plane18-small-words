// Task 1c: independent recount of the fixed-row block classes of the f=7 flag case (o21.md H5), replacing fa7.cpp.
// Method: COLUMN-wise.  The 6 x 14 matrix (rows = fixed lines 1..6, columns = blocks) is built column by column:
// blocks 0,1,2 (a0 = 2,1,1) are chosen as arbitrary vectors, blocks 3..13 (a0 = 0) as a non-increasing sequence
// (= multiset) of vectors in {0,1,2,...}^6.  Rows are NOT symmetry-broken (all orderings generated).
// Final row test: type A = (sum 6, norm 8, a.a0 = 2) [one 2, four 1], type B = (sum 5, norm 5, a.a0 = 1);
// pairwise a_i.a_k = 2.  Block conditions (with a0): sum_i a_i(b)^2 <= 7, sum_i a_i(b) <= 7.
// Equivalence: permutations of the 6 rows, swap of blocks 1<->2, permutations of blocks 3..13.
// Canonical form: least (sorted column list of blocks 3..13, then blocks 0,1,2, then row types) over 720 x 2.
// Also reads matrices from argv[1] (one per line: 84 ints row-major 6 x 14, then 6 types) and prints their classes.
#include <bits/stdc++.h>
using namespace std;
typedef array<int, 6> Col;
vector<Col> cand[3]; // candidates for block kind: 0 -> a0=2, 1 -> a0=1, 2 -> a0=0
int a0v[14] = {2, 1, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0};
Col M[14]; int rs[6], rn[6], rd0[6], rp[6][6];
long long leaves = 0; set<vector<int>> classes;
vector<int> canon(const Col* m) {
    vector<int> best; int p[6] = {0, 1, 2, 3, 4, 5};
    do for (int sw = 0; sw < 2; sw++) {
        vector<Col> rest; for (int b = 3; b < 14; b++) { Col c; for (int r = 0; r < 6; r++) c[r] = m[b][p[r]]; rest.push_back(c); }
        sort(rest.begin(), rest.end());
        vector<int> key; for (auto& c : rest) for (int x : c) key.push_back(x);
        int ord[3] = {0, sw ? 2 : 1, sw ? 1 : 2};
        for (int k = 0; k < 3; k++) for (int r = 0; r < 6; r++) key.push_back(m[ord[k]][p[r]]);
        if (best.empty() || key < best) best = key;
    } while (next_permutation(p, p + 6));
    return best;
}
bool feasible_partial(int b) { // after adding column b
    for (int r = 0; r < 6; r++) { if (rs[r] > 6 || rn[r] > 8 || rd0[r] > 2) return false; }
    for (int r = 0; r < 6; r++) for (int s = r + 1; s < 6; s++) if (rp[r][s] > 2) return false;
    return true;
}
void put(int b, const Col& c, int sg) {
    for (int r = 0; r < 6; r++) { rs[r] += sg * c[r]; rn[r] += sg * c[r] * c[r]; rd0[r] += sg * c[r] * a0v[b]; }
    for (int r = 0; r < 6; r++) for (int s = r + 1; s < 6; s++) rp[r][s] += sg * c[r] * c[s];
}
void leaf() {
    for (int r = 0; r < 6; r++) {
        bool A = rs[r] == 6 && rn[r] == 8 && rd0[r] == 2, B = rs[r] == 5 && rn[r] == 5 && rd0[r] == 1;
        if (!A && !B) return;
    }
    for (int r = 0; r < 6; r++) for (int s = r + 1; s < 6; s++) if (rp[r][s] != 2) return;
    leaves++; classes.insert(canon(M));
}
void rec(int b, int lastidx) {
    if (b == 14) { leaf(); return; }
    int kind = b == 0 ? 0 : (b <= 2 ? 1 : 2);
    int start = (kind == 2 && b > 3) ? lastidx : 0;
    for (int k = start; k < (int)cand[kind].size(); k++) {
        const Col& c = cand[kind][k]; M[b] = c; put(b, c, 1);
        if (feasible_partial(b)) rec(b + 1, k);
        put(b, c, -1);
    }
}
int main(int argc, char** argv) {
    // candidates: entries 0..2 (rows have at most one 2 and no larger entry: norm 8 / 5 with sum 6 / 5)
    for (int x = 0; x < 729; x++) {
        Col c; int y = x, s = 0, q = 0; for (int r = 0; r < 6; r++) { c[r] = y % 3; y /= 3; s += c[r]; q += c[r] * c[r]; }
        for (int kind = 0; kind < 3; kind++) { int a = kind == 0 ? 2 : (kind == 1 ? 1 : 0);
            if (q + a * a <= 7 && s + a <= 7) cand[kind].push_back(c); }
    }
    for (int k = 0; k < 3; k++) sort(cand[k].begin(), cand[k].end());
    fprintf(stderr, "candidates %zu %zu %zu\n", cand[0].size(), cand[1].size(), cand[2].size());
    rec(0, 0);
    printf("leaves %lld classes %zu\n", leaves, classes.size());
    // B-row distribution: B rows are those with row sum 5; recover from canonical key (rows are columns of key)
    map<int, int> dist;
    for (auto& k : classes) { int nb = 0; for (int r = 0; r < 6; r++) { int s = 0; for (int b = 0; b < 14; b++) s += k[b * 6 + r]; if (s == 5) nb++; } dist[nb]++; }
    printf("by #B:"); for (auto& [a, n] : dist) printf(" %d:%d", a, n); printf("\n");
    if (argc > 1) { // compare with external list
        FILE* f = fopen(argv[1], "r"); int idx = 0; int x; set<vector<int>> ext;
        while (true) { Col m[14]; bool ok = true;
            for (int r = 0; r < 6 && ok; r++) for (int b = 0; b < 14; b++) { if (fscanf(f, "%d", &x) != 1) { ok = false; break; } m[b][r] = x; }
            if (!ok) break;
            auto k = canon(m); ext.insert(k); printf("EXT %d %s\n", idx, classes.count(k) ? "in" : "MISSING"); idx++; }
        printf("external %d matrices, %zu distinct classes, all in enumeration: %s\n", idx, ext.size(), includes(classes.begin(), classes.end(), ext.begin(), ext.end()) ? "yes" : "no");
    }
}
