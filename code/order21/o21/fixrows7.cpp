// Implementation B (independent of the CNF encoders): exhaustive search for the t-fixed rows of a 7:3 lift.
// Points (j,g), g in Z_7; fixed row i has sets S_ij (7-bit masks).  t: S_{i, cp j} = 2 S_ij.
//  fixed column j: S_ij is a union of {0}, H={1,2,4}, 3H={3,5,6}.
//  column 3-cycle (j, cp j, cp^2 j): S_ij = T, S_{i,cp j} = 2T, S_{i,cp^2 j} = 4T.
// Conditions (necessary for a plane): |S_ij| = K_ij;
//  row self: for h != 0, sum_j |S_ij cap (S_ij + h)| = 1;  row pair: for all h, sum_j |S_ij cap (S_kj + h)| = 1;
//  column pairs: for columns j <= j2 and d (d != 0 if j = j2): sum_i |S_ij cap (S_ij2 + d)| <= 1.
// Normalisation (different from implementation A): for each column cycle, the first row (input order) with K > 0
// on it takes T lexicographically minimal (as a bitmask) among its 7 translates.  No multiplier normalisation.
// Input (stdin): m / cp[0..m-1] / nR / nR rows of K.  Args: [cap] stop after cap solutions.
#include <bits/stdc++.h>
using namespace std;
int m, nR; vector<int> cp; vector<vector<int>> KR;
vector<vector<vector<uint8_t>>> cand;
inline uint8_t rot(uint8_t s, int h) { h = ((h % 7) + 7) % 7; return (uint8_t)(((s << h) | (s >> (7 - h))) & 127); } // {x+h}
inline uint8_t mulm(uint8_t s, int u) { uint8_t r = 0; for (int x = 0; x < 7; x++) if (s >> x & 1) r |= 1 << (x * u % 7); return r; }
vector<int> cycStart; // for each column: -1 if fixed; else index of the first column of its cycle
vector<int> firstRow;  // per column cycle start: first row with K>0
long long nsol = 0, nodes = 0, cap = 1;
vector<uint8_t> cur;
void gen(int r, int j, vector<int> &diff) {
    if (j == m) {
        for (int h = 1; h < 7; h++) if (diff[h] != 1) return;
        cand[r].push_back(cur); return;
    }
    if (cp[j] != j && cycStart[j] != j) { gen(r, j + 1, diff); return; } // filled with the cycle start
    int k = KR[r][j];
    vector<uint8_t> opts;
    if (cp[j] == j) { uint8_t parts[3] = {1, (1 << 1) | (1 << 2) | (1 << 4), (1 << 3) | (1 << 5) | (1 << 6)};
        for (int s = 0; s < 8; s++) { uint8_t T = 0; for (int b = 0; b < 3; b++) if (s >> b & 1) T |= parts[b]; if (__builtin_popcount(T) == k) opts.push_back(T); } }
    else for (int T = 0; T < 128; T++) if (__builtin_popcount(T) == k) {
        if (k > 0 && firstRow[j] == r) { bool mn = true; for (int g = 1; g < 7; g++) if (rot(T, g) < T) { mn = false; break; } if (!mn) continue; }
        opts.push_back((uint8_t)T); }
    for (uint8_t T : opts) {
        vector<int> cols; vector<uint8_t> sets;
        if (cp[j] == j) { cols.push_back(j); sets.push_back(T); }
        else { int c = j; uint8_t s = T; for (int t = 0; t < 3; t++) { cols.push_back(c); sets.push_back(s); c = cp[c]; s = mulm(s, 2); } }
        bool ok = true;
        for (size_t t = 0; t < cols.size(); t++) { cur[cols[t]] = sets[t]; for (int h = 1; h < 7; h++) { diff[h] += __builtin_popcount(sets[t] & rot(sets[t], h)); } }
        for (int h = 1; h < 7; h++) if (diff[h] > 1) ok = false;
        if (ok) gen(r, j + 1, diff);
        for (size_t t = 0; t < cols.size(); t++) for (int h = 1; h < 7; h++) diff[h] -= __builtin_popcount(sets[t] & rot(sets[t], h));
    }
}
vector<const vector<uint8_t>*> chosen; vector<int> colcnt; // [j][j2][d]
inline int &CC(int j, int j2, int d) { return colcnt[(j * m + j2) * 7 + d]; }
bool addRow(const vector<uint8_t> &f, int sg) {
    bool ok = true;
    for (int j = 0; j < m; j++) if (f[j]) for (int j2 = j; j2 < m; j2++) if (f[j2])
        for (int d = 0; d < 7; d++) { if (j == j2 && d == 0) continue;
            int c = __builtin_popcount(f[j] & rot(f[j2], d)); if (c) { int &v = CC(j, j2, d); v += sg * c; if (v > 1) ok = false; } }
    return ok;
}
void dfs(int r) {
    nodes++;
    if (r == nR) { nsol++; return; }
    for (auto &f : cand[r]) {
        bool ok = true;
        for (int k = 0; k < r && ok; k++) {
            const vector<uint8_t> &g = *chosen[k];
            for (int h = 0; h < 7 && ok; h++) { int c = 0; for (int j = 0; j < m; j++) if (f[j] && g[j]) c += __builtin_popcount(f[j] & rot(g[j], h)); if (c != 1) ok = false; }
        }
        if (!ok) continue;
        if (addRow(f, +1)) { chosen.push_back(&f); dfs(r + 1); chosen.pop_back(); }
        addRow(f, -1);
        if (nsol >= cap) return;
    }
}
int main(int argc, char **argv) {
    if (argc > 1) cap = atoll(argv[1]);
    if (scanf("%d", &m) != 1) return 1; cp.resize(m); for (auto &v : cp) scanf("%d", &v);
    scanf("%d", &nR); KR.assign(nR, vector<int>(m)); for (auto &r : KR) for (auto &v : r) scanf("%d", &v);
    cycStart.assign(m, -1); firstRow.assign(m, -1);
    for (int j = 0; j < m; j++) if (cp[j] != j) { int s = j, c = cp[j]; while (c != j) { s = min(s, c); c = cp[c]; } cycStart[j] = s; }
    for (int j = 0; j < m; j++) if (cp[j] != j && cycStart[j] == j) for (int r = 0; r < nR; r++) if (KR[r][j] > 0) { firstRow[j] = r; break; }
    cand.resize(nR); cur.assign(m, 0);
    for (int r = 0; r < nR; r++) { vector<int> diff(7, 0); gen(r, 0, diff); fprintf(stderr, "row %d candidates %zu\n", r, cand[r].size()); }
    colcnt.assign(m * m * 7, 0);
    dfs(0);
    printf("solutions %lld%s nodes %lld\n", nsol, nsol >= cap ? "+" : "", nodes);
}
