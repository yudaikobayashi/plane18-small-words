// Implementation B (independent of the CNF encoders): exhaustive search for the t-fixed rows of a lift.
// Model: points (j,g), g in Z_p; a t-fixed line orbit i gives phi_i : Z_p\{0} -> columns, x in S_{i,phi_i(x)},
// with phi_i(mult*x) = cp(phi_i(x)) (t-equivariance), |phi_i^{-1}(j)| = K_ij.
// Conditions checked (all necessary for a plane):
//  (row self)   for d != 0: #{x : x, x-d != 0, phi_i(x) = phi_i(x-d)} = 1
//  (row pair)   for d != 0: #{x : x, x-d != 0, phi_i(x) = phi_k(x-d)} = 1        (i != k fixed rows)
//  (col part.)  phi_i(x) != phi_k(x)                                              (column partition, <= 1)
//  (col pairs)  for columns j, j' and d != 0: #{(i,x): phi_i(x)=j, phi_i(x-d)=j'} <= 1 over the chosen rows
// No multiplier normalisation (complete search over everything).
// Input (stdin): p mult m / cp[0..m-1] / nR / nR rows of K (m ints each).   Output: number of solutions.
#include <cstdio>
#include <vector>
#include <cstring>
#include <cstdlib>
using namespace std;
int p, mult, m, nR; vector<int> cp; vector<vector<int>> KR;
vector<vector<vector<int>>> cand; // cand[r] = list of phi (index x=1..p-1)
vector<int> orbRep, orbSize;
int norm = 1; long long nsol = 0, nodes = 0; long long cap = 1000000;
// generation
vector<int> phi, cnt;
void gen(int r, int o) {
    if (o == (int)orbRep.size()) {
        for (int j = 0; j < m; j++) if (cnt[j] != KR[r][j]) return;
        for (int d = 1; d < p; d++) { int c = 0;
            for (int x = 1; x < p; x++) { int y = ((x - d) % p + p) % p; if (y && phi[x] == phi[y]) c++; }
            if (c != 1) return; }
        cand[r].push_back(phi); return;
    }
    int x0 = orbRep[o], s = orbSize[o];
    for (int c = 0; c < m; c++) {
        if (!KR[r][c]) continue;
        int cc = c; for (int k = 0; k < s; k++) cc = cp[cc];
        if (cc != c) continue; // pi^s must fix the column
        // assign
        int x = x0, col = c; bool ok = true; vector<int> touched;
        for (int k = 0; k < s; k++) { phi[x] = col; cnt[col]++; touched.push_back(col); if (cnt[col] > KR[r][col]) ok = false; x = x * mult % p; col = cp[col]; }
        if (ok) gen(r, o + 1);
        for (int t : touched) cnt[t]--;
    }
}
vector<const vector<int>*> chosen; vector<int> cpc; // column-pair counts [j][j'][d]
inline int &CP(int j, int j2, int d) { return cpc[(j * m + j2) * p + d]; }
bool addRow(const vector<int> &f, int sign) {
    bool ok = true;
    for (int x = 1; x < p; x++) for (int y = 1; y < p; y++) if (x != y) {
        int d = ((x - y) % p + p) % p; int &v = CP(f[x], f[y], d); v += sign; if (v > 1) ok = false; }
    return ok;
}
void dfs(int r) {
    nodes++;
    if (r == nR) { nsol++; return; }
    for (auto &f : cand[r]) {
        bool ok = true;
        for (int k = 0; k < r && ok; k++) {
            const vector<int> &g = *chosen[k];
            for (int x = 1; x < p; x++) if (f[x] == g[x]) { ok = false; break; }
            for (int d = 1; d < p && ok; d++) { int c = 0;
                for (int x = 1; x < p; x++) { int y = ((x - d) % p + p) % p; if (y && f[x] == g[y]) c++; }
                if (c != 1) ok = false; }
        }
        if (!ok) continue;
        bool ok2 = addRow(f, +1);
        if (ok2) { chosen.push_back(&f); dfs(r + 1); chosen.pop_back(); }
        addRow(f, -1);
        if (nsol >= cap) return;
    }
}
int main(int argc, char **argv) {
    if (argc > 1) cap = atoll(argv[1]);
    if (argc > 2) norm = atoi(argv[2]);
    scanf("%d %d %d", &p, &mult, &m); cp.resize(m); for (auto &v : cp) scanf("%d", &v);
    scanf("%d", &nR); KR.assign(nR, vector<int>(m)); for (auto &r : KR) for (auto &v : r) scanf("%d", &v);
    vector<int> seen(p, 0);
    for (int x = 1; x < p; x++) if (!seen[x]) { int s = 0, y = x; do { seen[y] = 1; s++; y = y * mult % p; } while (y != x); orbRep.push_back(x); orbSize.push_back(s); }
    cand.resize(nR); phi.assign(p, -1); cnt.assign(m, 0);
    for (int r = 0; r < nR; r++) { gen(r, 0); fprintf(stderr, "row %d candidates %zu\n", r, cand[r].size()); }
    if (norm && p > 2) { // keep row-0 candidates that are lex-minimal among phi(u^-1 x), u a unit of Z_p
        vector<vector<int>> keep;
        for (auto &f : cand[0]) { bool mn = true;
            for (int u = 2; u < p && mn; u++) { int ui = -1; for (int v = 1; v < p; v++) if (u * v % p == 1) ui = v;
                if (ui < 0) continue;
                for (int x = 1; x < p; x++) { int g = f[ui * x % p]; if (g < f[x]) { mn = false; break; } if (g > f[x]) break; } }
            if (mn) keep.push_back(f); }
        cand[0] = keep; fprintf(stderr, "row 0 after multiplier normalisation %zu\n", keep.size()); }
    cpc.assign(m * m * p, 0);
    dfs(0);
    printf("solutions %lld%s nodes %lld\n", nsol, nsol >= cap ? "+" : "", nodes);
}
