// rowgen2.cpp -- implementation 2 (c5mix) of level B, on the EXPLICIT partial net written by export2.py.
// No row-count formulas: a T base point tau is a choice of one block per block class; all counts are
// "number of classes K where the two points' blocks agree", with g acting through the explicit permutations.
//   tau vs each explicit F/M point: 3 common blocks;  tau vs g.tau (g != e): 3;
//   two rows u != v:  tau_u vs g.tau_v : 0 if g = e (same class T(e)) else 3.
// Labelling: rows w < 3 lie on Rf_w = j^w Rf_0 (Rf_0 = block 0 of export, class 0); rows 3..p are "free"
// (any block in every class) and ordered by candidate index.
// usage: rowgen2 instfile p
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#include <algorithm>
#include <chrono>
using namespace std;

static int B, NK, NH, NP, p, g6;
static vector<int> bcls; static vector<vector<int>> GB, GBi, members;
static vector<vector<char>> onY;   // onY[y][b]
static vector<vector<int>> clsact;  // clsact[g][K] = class of g.(blocks of K)
static int Rf[3];
typedef vector<short> Rowv;        // block per class
static vector<Rowv> W[4];          // types 0,1,2 (forced Rf_w), 3 = free
static Rowv cur; static vector<int> order;
static int cy[64], cs[16];
static long long nodes;
static int forcedRf;

static void dfs(int pos) {
    nodes++;
    if (pos == NK) {
        for (int y = 0; y < NP; y++) if (cy[y] != 3) return;
        for (int g = 1; g < NH; g++) if (cs[g] != 3) return;
        W[forcedRf < 0 ? 3 : forcedRf].push_back(cur); return;
    }
    int K = order[pos];
    int rem = NK - pos - 1;
    for (int b : members[K]) {
        if (forcedRf >= 0 && K == bcls[Rf[forcedRf]] && b != Rf[forcedRf]) continue;
        bool ok = true;
        for (int y = 0; y < NP; y++) if (onY[y][b] && cy[y] + 1 > 3) ok = false;
        if (!ok) continue;
        // self pairs: for g != e, classes K and K' = g^-1 K (compare b with g.b_{K'}), and K'' = g K (b_{K''} vs g.b)
        cur[K] = b;
        // recompute increments explicitly (assigned = classes order[0..pos])
        int add[16] = {0};
        for (int g = 1; g < NH; g++) {
            for (int q = 0; q <= pos; q++) {
                int K2 = order[q];
                // pair (K, K2): K == g.K2 ?  then compare cur[K] with GB[g][cur[K2]]
                if (clsact[g][K2] == K && cur[K] == GB[g][cur[K2]]) add[g]++;
                if (K2 != K && clsact[g][K] == K2 && cur[K2] == GB[g][cur[K]]) add[g]++;
            }
        }
        for (int g = 1; g < NH; g++) if (cs[g] + add[g] > 3) ok = false;
        if (ok) {
            for (int y = 0; y < NP; y++) if (onY[y][b]) cy[y]++;
            for (int g = 1; g < NH; g++) cs[g] += add[g];
            bool lb = true;
            for (int y = 0; y < NP; y++) if (cy[y] + rem < 3) lb = false;
            if (lb) dfs(pos + 1);
            for (int y = 0; y < NP; y++) if (onY[y][b]) cy[y]--;
            for (int g = 1; g < NH; g++) cs[g] -= add[g];
        }
        cur[K] = -1;
    }
}

static int common(const Rowv& u, int g, const Rowv& v) {   // tau_u vs g.tau_v
    int n = 0;
    for (int K = 0; K < NK; K++) if (u[clsact[g][K]] == GB[g][v[K]]) n++;
    return n;
}
static bool pairok(const Rowv& u, const Rowv& v) {
    for (int g = 0; g < NH; g++) if (common(u, g, v) != (g == 0 ? 0 : 3)) return false;
    return true;
}
static long long nsol, nodesB;
static int rowType(int r) { return r < 3 ? r : 3; }
static int chosen[6];
static void clique(vector<vector<int>>& L, vector<int>& placed) {
    nodesB++;
    int best = -1; size_t bs = (size_t)-1;
    for (int x = 0; x < g6; x++) if (!placed[x] && L[x].size() < bs) { bs = L[x].size(); best = x; }
    if (best < 0) { nsol++; return; }
    if (bs == 0) return;
    placed[best] = 1;
    for (int idx : L[best]) {
        const Rowv& X = W[rowType(best)][idx];
        vector<vector<int>> L2(g6); bool dead = false;
        for (int y = 0; y < g6 && !dead; y++) {
            if (placed[y]) continue;
            for (int j : L[y]) {
                if (best >= 3 && y >= 3) { if (y > best && j <= idx) continue; if (y < best && j >= idx) continue; }
                if (pairok(X, W[rowType(y)][j])) L2[y].push_back(j);
            }
            if (L2[y].empty()) dead = true;
        }
        if (!dead) { chosen[best] = idx; clique(L2, placed); }
    }
    placed[best] = 0;
}

int main(int argc, char** argv) {
    FILE* f = fopen(argv[1], "r"); p = atoi(argv[2]); g6 = p + 1;
    int inst = 0; long long totsol = 0;
    while (fscanf(f, "%d %d %d %d", &B, &NK, &NH, &NP) == 4) {
        auto t0 = chrono::steady_clock::now();
        bcls.assign(B, 0); for (int b = 0; b < B; b++) fscanf(f, "%d", &bcls[b]);
        GB.assign(NH, vector<int>(B)); for (int g = 0; g < NH; g++) for (int b = 0; b < B; b++) fscanf(f, "%d", &GB[g][b]);
        onY.assign(NP, vector<char>(B, 0));
        for (int y = 0; y < NP; y++) for (int k = 0; k < NK; k++) { int b; fscanf(f, "%d", &b); onY[y][b] = 1; }
        int fx[3]; for (int i = 0; i < 3; i++) fscanf(f, "%d", &fx[i]);
        members.assign(NK, {}); for (int b = 0; b < B; b++) members[bcls[b]].push_back(b);
        clsact.assign(NH, vector<int>(NK));
        for (int g = 0; g < NH; g++) for (int K = 0; K < NK; K++) {
            int K2 = bcls[GB[g][members[K][0]]];
            for (int b : members[K]) if (bcls[GB[g][b]] != K2) { fprintf(stderr, "class action not well defined\n"); return 2; }
            clsact[g][K] = K2;
        }
        if (bcls[fx[0]] != 0) { fprintf(stderr, "Rf_0 not in class 0\n"); return 2; }
        for (int i = 0; i < 3; i++) Rf[i] = GB[p * i][fx[0]];
        order.clear(); for (int K = 0; K < NK; K++) order.push_back(K);
        cur.assign(NK, -1);
        nodes = 0;
        for (int t = 0; t < 4; t++) {
            W[t].clear(); forcedRf = t < 3 ? t : -1;
            memset(cy, 0, sizeof cy); memset(cs, 0, sizeof cs);
            if (t < 3 || p >= 3) dfs(0);
        }
        nsol = 0; nodesB = 0;
        vector<vector<int>> L(g6); vector<int> placed(g6, 0); bool empty = false;
        for (int x = 0; x < g6; x++) { for (size_t j = 0; j < W[rowType(x)].size(); j++) L[x].push_back(j); if (L[x].empty()) empty = true; }
        if (!empty) clique(L, placed);
        double tt = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
        printf("inst %d: W %zu %zu %zu free %zu nodes %lld sol %lld nodesB %lld t %.2f\n", inst, W[0].size(), W[1].size(), W[2].size(), W[3].size(), nodes, nsol, nodesB, tt);
        fflush(stdout);
        totsol += nsol; inst++;
    }
    printf("RESULT2 p=%d instances=%d solutions=%lld\n", p, inst, totsol);
    return 0;
}
