// Implementation B2: same model as fixrows.cpp (no CNF), faster: every condition of the fixed-row subproblem
// is a condition on single rows or on pairs of rows, so the search is a clique search in an nR-partite
// compatibility graph (bitsets).
//  single row: |phi^-1(j)| = K_j, equivariance, self differences exactly once, own column-pair keys distinct
//  pair (r,k): phi_r(x) != phi_k(x); for each d != 0 exactly one x with phi_r(x) = phi_k(x-d);
//              column-pair keys (phi(x), phi(y), x-y), x != y, of the two rows disjoint.
// Row 0 normalised: lex-minimal among phi(u^-1 x) over units u (argument 2 = 0 switches this off).
// Input as fixrows.cpp.  Output: number of solutions (cliques), capped by argument 1.
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <cstdint>
#include <algorithm>
using namespace std;
int p, mult, m, nR; vector<int> cp; vector<vector<int>> KR;
vector<int> orbRep, orbSize;
struct Row { vector<int> phi; vector<uint64_t> keys; };
vector<vector<Row>> cand;
int KW; // words for keys
vector<int> phi, cnt;
void gen(int r, int o) {
    if (o == (int)orbRep.size()) {
        for (int j = 0; j < m; j++) if (cnt[j] != KR[r][j]) return;
        for (int d = 1; d < p; d++) { int c = 0;
            for (int x = 1; x < p; x++) { int y = ((x - d) % p + p) % p; if (y && phi[x] == phi[y]) c++; }
            if (c != 1) return; }
        Row R; R.phi = phi; R.keys.assign(KW, 0);
        for (int x = 1; x < p; x++) for (int y = 1; y < p; y++) if (x != y) {
            int key = (phi[x] * m + phi[y]) * p + ((x - y) % p + p) % p;
            if (R.keys[key >> 6] >> (key & 63) & 1) return; // own column-pair key twice
            R.keys[key >> 6] |= 1ULL << (key & 63); }
        cand[r].push_back(R); return;
    }
    int x0 = orbRep[o], s = orbSize[o];
    for (int c = 0; c < m; c++) {
        if (!KR[r][c]) continue;
        int cc = c; for (int k = 0; k < s; k++) cc = cp[cc];
        if (cc != c) continue;
        int x = x0, col = c; bool ok = true; vector<int> touched;
        for (int k = 0; k < s; k++) { phi[x] = col; cnt[col]++; touched.push_back(col); if (cnt[col] > KR[r][col]) ok = false; x = x * mult % p; col = cp[col]; }
        if (ok) gen(r, o + 1);
        for (int t : touched) cnt[t]--;
    }
}
bool compat(const Row &A, const Row &B) {
    for (int x = 1; x < p; x++) if (A.phi[x] == B.phi[x]) return false;
    for (int d = 1; d < p; d++) { int c = 0;
        for (int x = 1; x < p; x++) { int y = ((x - d) % p + p) % p; if (y && A.phi[x] == B.phi[y]) { if (++c > 1) return false; } }
        if (c != 1) return false; }
    for (int w = 0; w < KW; w++) if (A.keys[w] & B.keys[w]) return false;
    return true;
}
typedef vector<uint64_t> BS;
vector<vector<vector<BS>>> CM; // CM[r][k][a] bitset over cand[k], for r != k
long long nsol = 0, cap = 1000000000LL, nodes = 0;
void dfs(vector<BS> &allowed, vector<int> &done, int left) {
    nodes++;
    if (!left) { nsol++; return; }
    int best = -1; long best_c = -1;
    for (int r = 0; r < nR; r++) if (!done[r]) { long c = 0; for (auto w : allowed[r]) c += __builtin_popcountll(w);
        if (best < 0 || c < best_c) { best = r; best_c = c; } }
    if (best_c == 0) return;
    done[best] = 1;
    BS cur = allowed[best];
    for (size_t w = 0; w < cur.size(); w++) while (cur[w]) {
        int b = __builtin_ctzll(cur[w]); cur[w] &= cur[w] - 1; int a = w * 64 + b;
        vector<BS> na = allowed;
        for (int r = 0; r < nR; r++) if (!done[r]) for (size_t v = 0; v < na[r].size(); v++) na[r][v] &= CM[best][r][a][v];
        dfs(na, done, left - 1);
        if (nsol >= cap) break;
    }
    done[best] = 0;
}
int main(int argc, char **argv) {
    if (argc > 1) cap = atoll(argv[1]);
    int norm = argc > 2 ? atoi(argv[2]) : 1;
    scanf("%d %d %d", &p, &mult, &m); cp.resize(m); for (auto &v : cp) scanf("%d", &v);
    scanf("%d", &nR); KR.assign(nR, vector<int>(m)); for (auto &r : KR) for (auto &v : r) scanf("%d", &v);
    KW = (m * m * p + 63) / 64;
    vector<int> seen(p, 0);
    for (int x = 1; x < p; x++) if (!seen[x]) { int s = 0, y = x; do { seen[y] = 1; s++; y = y * mult % p; } while (y != x); orbRep.push_back(x); orbSize.push_back(s); }
    cand.resize(nR); phi.assign(p, -1); cnt.assign(m, 0);
    for (int r = 0; r < nR; r++) { gen(r, 0); fprintf(stderr, "row %d candidates %zu\n", r, cand[r].size()); }
    vector<char> keep0(cand[0].size(), 1);
    if (norm) {
        for (size_t i = 0; i < cand[0].size(); i++) { auto &f = cand[0][i].phi;
            for (int u = 2; u < p && keep0[i]; u++) { int ui = -1; for (int v = 1; v < p; v++) if (u * v % p == 1) ui = v;
                if (ui < 0) continue;
                for (int x = 1; x < p; x++) { int g = f[ui * x % p]; if (g < f[x]) { keep0[i] = 0; break; } if (g > f[x]) break; } } }
    }
    CM.assign(nR, vector<vector<BS>>(nR));
    for (int r = 0; r < nR; r++) for (int k = 0; k < nR; k++) if (r != k) CM[r][k].assign(cand[r].size(), BS((cand[k].size() + 63) / 64, 0));
    for (int r = 0; r < nR; r++) for (int k = r + 1; k < nR; k++) {
        long long e = 0;
        for (size_t a = 0; a < cand[r].size(); a++) for (size_t b = 0; b < cand[k].size(); b++)
            if (compat(cand[r][a], cand[k][b])) { CM[r][k][a][b >> 6] |= 1ULL << (b & 63); CM[k][r][b][a >> 6] |= 1ULL << (a & 63); e++; }
        fprintf(stderr, "pair %d %d compatible %lld\n", r, k, e);
    }
    vector<BS> allowed(nR); for (int r = 0; r < nR; r++) allowed[r].assign((cand[r].size() + 63) / 64, ~0ULL);
    for (int r = 0; r < nR; r++) { size_t n = cand[r].size(); auto &v = allowed[r]; if (n % 64) v.back() = (1ULL << (n % 64)) - 1; if (!n) v.assign(v.size(), 0); }
    for (size_t i = 0; i < cand[0].size(); i++) if (!keep0[i]) allowed[0][i >> 6] &= ~(1ULL << (i & 63));
    vector<int> done(nR, 0);
    dfs(allowed, done, nR);
    printf("solutions %lld%s nodes %lld\n", nsol, nsol >= cap ? "+" : "", nodes);
}
