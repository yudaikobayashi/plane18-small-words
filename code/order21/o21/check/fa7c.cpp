// Task 1c (second method, replaces the slow fa7b column-multiset search): ROW-wise generation where the 11 blocks
// with a0 = 0 are UNLABELLED: they are kept as a multiset of partial columns (column refinement), and a new row
// chooses for every class (equal partial columns, multiplicity k) how many blocks get 2 and how many get 1.
// Blocks 0 (a0 = 2), 1, 2 (a0 = 1) are labelled.  All row orders are generated (no row symmetry breaking).
// Row types: A = one 2, four 1, a.a0 = 2;  B = five 1, a.a0 = 1.  Pairwise a_i.a_k = 2.
// Blocks: sum_i a_i(b)^2 <= 7, sum_i a_i(b) <= 7 including a0.
// Classes modulo row permutations, swap of blocks 1<->2, permutations of blocks 3..13 (canonical = least key).
#include <bits/stdc++.h>
using namespace std;
typedef vector<int> Col;  // partial column (values of rows so far)
int R = 6;
vector<array<int, 14>> rows; // completed rows: [b0,b1,b2, then values per expanded unlabelled block - not used]
set<vector<int>> classes; long long leaves = 0;
vector<int> canon(const vector<Col>& lab, const vector<Col>& unl) { // lab: 3 columns, unl: 11 columns, each of length 6
    vector<int> best; int p[6] = {0, 1, 2, 3, 4, 5};
    do for (int sw = 0; sw < 2; sw++) {
        vector<Col> rest; for (auto& c : unl) { Col d(6); for (int r = 0; r < 6; r++) d[r] = c[p[r]]; rest.push_back(d); }
        sort(rest.begin(), rest.end());
        vector<int> key; for (auto& c : rest) for (int x : c) key.push_back(x);
        int ord[3] = {0, sw ? 2 : 1, sw ? 1 : 2};
        for (int k = 0; k < 3; k++) for (int r = 0; r < 6; r++) key.push_back(lab[ord[k]][p[r]]);
        if (best.empty() || key < best) best = key;
    } while (next_permutation(p, p + 6));
    return best;
}
const int A0[3] = {2, 1, 1};
vector<Col> lab(3); map<Col, int> unl; // unl: partial column -> multiplicity (total 11)
int depth = 0;
// choose values for the new row on the unlabelled classes
vector<pair<Col, int>> cls; vector<array<int, 2>> pick; // pick[c] = {n2, n1}
int lv[3];
void finish_row();
void choose(int ci, int n2, int n1, vector<int>& dots) {
    // n2, n1: counts used so far (n2 <= 1 overall; n1 <= 5)
    if (ci == (int)cls.size()) {
        int t2 = n2 + (lv[0] == 2) + (lv[1] == 2) + (lv[2] == 2), t1 = n1 + (lv[0] == 1) + (lv[1] == 1) + (lv[2] == 1);
        int d0 = 2 * lv[0] + lv[1] + lv[2];
        bool A = t2 == 1 && t1 == 4 && d0 == 2, B = t2 == 0 && t1 == 5 && d0 == 1;
        if (!A && !B) return;
        for (int d : dots) if (d != 2) return;
        finish_row(); return;
    }
    const Col c = cls[ci].first; int k = cls[ci].second;
    int s = 0, q = 0; for (int x : c) { s += x; q += x * x; }
    for (int a = 0; a <= min(k, 1 - n2); a++) for (int b = 0; a + b <= k && n1 + b <= 5; b++) {
        if (a && (q + 4 > 7 || s + 2 > 7)) continue;
        if (b && (q + 1 > 7 || s + 1 > 7)) continue;
        bool ok = true; vector<int> nd = dots;
        for (int r = 0; r < depth; r++) { nd[r] += c[r] * (2 * a + b); if (nd[r] > 2) ok = false; }
        if (!ok) continue;
        pick[ci] = {a, b}; choose(ci + 1, n2 + a, n1 + b, nd);
    }
    pick[ci] = {0, 0};
}
void rec();
void finish_row() {
    // apply
    vector<Col> savelab = lab; map<Col, int> saveunl = unl;
    for (int k = 0; k < 3; k++) lab[k].push_back(lv[k]);
    map<Col, int> nu;
    for (size_t ci = 0; ci < cls.size(); ci++) {
        Col c = cls[ci].first; int k = cls[ci].second, a = pick[ci][0], b = pick[ci][1];
        Col c2 = c; c2.push_back(2); Col c1 = c; c1.push_back(1); Col c0 = c; c0.push_back(0);
        if (a) nu[c2] += a; if (b) nu[c1] += b; if (k - a - b) nu[c0] += k - a - b;
    }
    vector<pair<Col, int>> savecls = cls; vector<array<int, 2>> savepick = pick; int sl[3] = {lv[0], lv[1], lv[2]};
    unl = nu; depth++;
    rec();
    depth--; unl = saveunl; lab = savelab; cls = savecls; pick = savepick; for (int k = 0; k < 3; k++) lv[k] = sl[k];
}
void rec() {
    if (depth == R) {
        leaves++; vector<Col> u; for (auto& [c, k] : unl) for (int t = 0; t < k; t++) u.push_back(c);
        classes.insert(canon(lab, u)); return;
    }
    for (lv[0] = 0; lv[0] <= 2; lv[0]++) for (lv[1] = 0; lv[1] <= 2; lv[1]++) for (lv[2] = 0; lv[2] <= 2; lv[2]++) {
        bool ok = true; vector<int> dots(depth, 0);
        for (int k = 0; k < 3 && ok; k++) {
            int s = A0[k] + lv[k], q = A0[k] * A0[k] + lv[k] * lv[k];
            for (int x : lab[k]) { s += x; q += x * x; }
            if (s > 7 || q > 7) ok = false;
            for (int r = 0; r < depth; r++) dots[r] += lab[k][r] * lv[k];
        }
        if (!ok) continue;
        if ((lv[0] == 2) + (lv[1] == 2) + (lv[2] == 2) > 1) continue;
        int saved[3] = {lv[0], lv[1], lv[2]};
        cls.assign(unl.begin(), unl.end()); pick.assign(cls.size(), {0, 0});
        choose(0, 0, 0, dots);
        for (int k = 0; k < 3; k++) lv[k] = saved[k];
    }
}
int main(int argc, char** argv) {
    unl[Col()] = 11;
    rec();
    printf("leaves %lld classes %zu\n", leaves, classes.size());
    map<int, int> dist;
    for (auto& k : classes) { int nb = 0; for (int r = 0; r < 6; r++) { int s = 0; for (int b = 0; b < 14; b++) s += k[b * 6 + r]; if (s == 5) nb++; } dist[nb]++; }
    printf("by #B:"); for (auto& [a, n] : dist) printf(" %d:%d", a, n); printf("\n");
    if (argc > 1) {
        FILE* f = fopen(argv[1], "r"); int idx = 0, x; set<vector<int>> ext; int miss = 0;
        while (true) { vector<Col> m(14, Col(6)); bool ok = true;
            for (int r = 0; r < 6 && ok; r++) for (int b = 0; b < 14; b++) { if (fscanf(f, "%d", &x) != 1) { ok = false; break; } m[b][r] = x; }
            if (!ok) break;
            vector<Col> l3(m.begin(), m.begin() + 3), u(m.begin() + 3, m.end());
            auto k = canon(l3, u); ext.insert(k); if (!classes.count(k)) miss++; idx++; }
        printf("external %d matrices, %zu distinct, missing from enumeration %d, sets equal: %s\n", idx, ext.size(), miss, ext == classes ? "yes" : "no");
    }
}
