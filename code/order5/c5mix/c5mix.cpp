// c5mix.cpp -- implementation 1 (c5mix): j-invariant row model of the z-quotient net for G = C_p x <z,j>.
// See REPORT.md section 1 for the derivation.  H = <h,j> = Z_p x Z_3 acts on the net (z-orbits).
// Element g = (a, c) stored as index a + p*c.  Rows (H-orbit representatives of net points):
//   F  = Mf_0   (fixed by h; on Rf_0,Rf_1,Rf_2 and on U(g, -c(g) mod 3))
//   M  = mu     (class M_0; on R((sig_i, i)) for i<3 and on U(g, phM[g]))
//   T_w = tau_w (class T(e), w = 0..p; on Rf_w if w<3, on R((r_i, i)) for i != w, on U(g, ph[g]))
// Blocks: Rf_i (h-fixed, j: Rf_i -> Rf_{i+1}),  R(g) = g.rho (class R_{c(g)}),  U(g,w) = g.ups_w (class U(g)).
// Normalisations (all WLOG, REPORT.md 1.3): sig_0 = 0;  tau_i in Rf_i (i<3);  Mf_k in ups_k (k<3);
//   tau_3..tau_p ordered (candidate index increasing).
// Condition: two net points share 0 blocks if in the same class, else 3.  Checked for X = row base, Y = g.row.
// Modes:
//   c5mix levelA p out.txt                     -- all level A (sig1 sig2 phM[0..3p-1])
//   c5mix search p levelA.txt from to [solfile] -- level B for lines from..to-1 (0-based)
//   c5mix check p rowsfile                      -- verify complete row data (F implicit): M line then p+1 T lines
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#include <string>
#include <chrono>
#include <algorithm>
using namespace std;

static int p, g6, NH;  // g6 = p+1 values / rows, NH = 3p
static inline int A(int x) { return x % p; }
static inline int C(int x) { return x / p; }
static inline int mk(int a, int c) { return ((a % p + p) % p) + p * (((c % 3) + 3) % 3); }
static inline int mul(int x, int y) { return mk(A(x) + A(y), C(x) + C(y)); }
static inline int inv(int x) { return mk(-A(x), -C(x)); }
static int MUL[15][15], INV[15];

struct Row { int kind; int F[3]; int R[3]; int ph[15]; };   // kind 0=F,1=M,2=T
static Row rowF, rowM;

// generic count |L(X) cap g L(Y)|
static int count(const Row& X, int g, const Row& Y) {
    int a = A(g), c = C(g), n = 0;
    for (int i = 0; i < 3; i++) {
        int i2 = ((i - c) % 3 + 3) % 3;
        if (X.F[i] && Y.F[i2]) n++;
        if (X.R[i] >= 0 && Y.R[i2] >= 0 && ((X.R[i] - a - Y.R[i2]) % p + p) % p == 0) n++;
    }
    int gi = INV[g];
    for (int x = 0; x < NH; x++) if (X.ph[x] == Y.ph[MUL[gi][x]]) n++;
    return n;
}
static int target(const Row& X, int g, const Row& Y) {
    bool same = (X.kind < 2 && Y.kind < 2 && C(g) == 0) || (X.kind == 2 && Y.kind == 2 && g == 0);
    return same ? 0 : 3;
}
static bool pairok(const Row& X, const Row& Y, bool sameRow) {
    for (int g = 0; g < NH; g++) {
        if (sameRow && (g == 0 || (X.kind == 0 && C(g) == 0))) continue;   // g.X == X
        if (count(X, g, Y) != target(X, g, Y)) return false;
    }
    return true;
}

static void initGroup() {
    g6 = p + 1; NH = 3 * p;
    for (int x = 0; x < NH; x++) { INV[x] = inv(x); for (int y = 0; y < NH; y++) MUL[x][y] = mul(x, y); }
    rowF.kind = 0; for (int i = 0; i < 3; i++) { rowF.F[i] = 1; rowF.R[i] = -1; }
    for (int x = 0; x < NH; x++) rowF.ph[x] = ((-C(x)) % 3 + 3) % 3;
    rowM.kind = 1; for (int i = 0; i < 3; i++) rowM.F[i] = 0;
}

// ---------------- level A ----------------
static void levelA(const char* fn) {
    FILE* f = fopen(fn, "w");
    vector<vector<int>> bij[3];
    for (int c = 0; c < 3; c++) {
        vector<int> v; for (int x = 0; x <= p; x++) if (x != (3 - c) % 3) v.push_back(x);
        do bij[c].push_back(v); while (next_permutation(v.begin(), v.end()));
    }
    long long nA = 0, tried = 0;
    for (int s1 = 0; s1 < p; s1++) for (int s2 = 0; s2 < p; s2++) {
        rowM.R[0] = 0; rowM.R[1] = s1; rowM.R[2] = s2;
        size_t nb = bij[0].size();
        for (size_t b0 = 0; b0 < nb; b0++) for (size_t b1 = 0; b1 < nb; b1++) for (size_t b2 = 0; b2 < nb; b2++) {
            const vector<int>* bs[3] = {&bij[0][b0], &bij[1][b1], &bij[2][b2]};
            for (int c = 0; c < 3; c++) for (int a = 0; a < p; a++) rowM.ph[mk(a, c)] = (*bs[c])[a];
            tried++;
            if (!pairok(rowM, rowM, true)) continue;
            if (!pairok(rowF, rowM, false)) continue;
            nA++;
            fprintf(f, "%d %d", s1, s2); for (int x = 0; x < NH; x++) fprintf(f, " %d", rowM.ph[x]); fprintf(f, "\n");
        }
    }
    fclose(f);
    printf("RESULT levelA p=%d tried=%lld levelA=%lld\n", p, tried, nA);
}

// ---------------- level B: candidate generation ----------------
static vector<Row> W[6];
static int gw;               // type
static Row cur;
static int crossM[15], autoc[15], Fc[3], Tauto0;
static vector<int> posOfM[6];   // positions x with phM[x] == v
static long long gnodes;

static void gen_ph(int pos) {
    gnodes++;
    int TF = 3 - (gw < 3 ? 1 : 0);
    if (pos == NH) {
        for (int g = 0; g < NH; g++) if (crossM[g] != 3) return;
        for (int g = 1; g < NH; g++) if (autoc[g] != 3) return;
        for (int c = 0; c < 3; c++) if (Fc[c] != TF) return;
        // independent re-check with the generic counter
        if (!pairok(rowM, cur, false) || !pairok(rowF, cur, false) || !pairok(cur, cur, true)) { fprintf(stderr, "INTERNAL mismatch\n"); exit(2); }
        W[gw].push_back(cur); return;
    }
    int x = pos, cx = C(x);
    int rem = NH - pos - 1;   // positions after this one
    for (int v = 0; v <= p; v++) {
        int c0 = -1;
        if (v < 3) { c0 = ((-v - cx) % 3 + 6) % 3; if (Fc[c0] >= TF) continue; }
        // cross with M: for g' with phM[g'] == v, g = g' x^{-1}
        int gl[3], ng = 0; bool ok = true;
        for (int gp : posOfM[v]) { int g = MUL[gp][INV[x]]; gl[ng++] = g; if (crossM[g] + 1 > 3) ok = false; }
        if (!ok) continue;
        // autocorrelation with earlier positions y with ph[y] == v
        int al[30], na = 0;
        for (int y = 0; y < pos && ok; y++) if (cur.ph[y] == v) {
            int g1 = MUL[x][INV[y]], g2 = INV[g1];
            al[na++] = g1; al[na++] = g2;
        }
        for (int k = 0; k < na; k++) autoc[al[k]]++;
        for (int k = 0; k < na; k++) if (autoc[al[k]] > 3) ok = false;
        if (ok) {
            for (int k = 0; k < ng; k++) crossM[gl[k]]++;
            if (c0 >= 0) Fc[c0]++;
            cur.ph[x] = v;
            // lower-bound pruning on crossM: each later position adds at most 3 (once per c) to sum, weak; use per-g bound: each later position adds <=1
            bool lb = true;
            for (int g = 0; g < NH && lb; g++) if (crossM[g] + rem < 3) lb = false;
            for (int g = 1; g < NH && lb; g++) if (autoc[g] + 2 * rem < 3) lb = false;
            if (lb) gen_ph(pos + 1);
            cur.ph[x] = -1;
            if (c0 >= 0) Fc[c0]--;
            for (int k = 0; k < ng; k++) crossM[gl[k]]--;
        }
        for (int k = 0; k < na; k++) autoc[al[k]]--;
    }
}
static void gen_r(int i) {
    if (i == 3) {
        // R parts of crossM and autoc
        int saveM[15], saveA[15];
        memcpy(saveM, crossM, sizeof crossM); memcpy(saveA, autoc, sizeof autoc);
        bool ok = true;
        for (int g = 0; g < NH; g++) {
            int a = A(g), c = C(g);
            for (int i1 = 0; i1 < 3; i1++) {
                int i2 = ((i1 - c) % 3 + 3) % 3;
                if (rowM.R[i1] >= 0 && cur.R[i2] >= 0 && ((rowM.R[i1] - a - cur.R[i2]) % p + p) % p == 0) crossM[g]++;
                if (g && cur.R[i1] >= 0 && cur.R[i2] >= 0 && ((cur.R[i1] - a - cur.R[i2]) % p + p) % p == 0) autoc[g]++;
                if (g && cur.F[i1] && cur.F[i2]) autoc[g]++;
            }
            if (crossM[g] > 3 || (g && autoc[g] > 3)) ok = false;
        }
        if (ok) gen_ph(0);
        memcpy(crossM, saveM, sizeof crossM); memcpy(autoc, saveA, sizeof autoc);
        return;
    }
    if (gw < 3 && i == gw) { cur.R[i] = -1; cur.F[i] = 1; gen_r(i + 1); cur.F[i] = 0; return; }
    for (int v = 0; v < p; v++) { cur.R[i] = v; gen_r(i + 1); }
    cur.R[i] = -1;
}
static void genAll() {
    for (int v = 0; v <= p; v++) { posOfM[v].clear(); for (int x = 0; x < NH; x++) if (rowM.ph[x] == v) posOfM[v].push_back(x); }
    for (int w = 0; w <= p; w++) {
        W[w].clear();
        if (w > 3) { W[w] = W[3]; continue; }
        gw = w; cur.kind = 2; for (int i = 0; i < 3; i++) { cur.F[i] = 0; cur.R[i] = -1; }
        for (int x = 0; x < NH; x++) cur.ph[x] = -1;
        memset(crossM, 0, sizeof crossM); memset(autoc, 0, sizeof autoc); memset(Fc, 0, sizeof Fc);
        gen_r(0);
    }
}

// ---------------- level B: clique ----------------
static long long nsol, nodesB;
static int chosen[6];
static FILE* solout = nullptr;
static long long curLine;
static void clique(vector<vector<int>>& L, vector<int>& placed) {
    nodesB++;
    int best = -1; size_t bs = (size_t)-1;
    for (int x = 0; x < g6; x++) if (!placed[x] && L[x].size() < bs) { bs = L[x].size(); best = x; }
    if (best < 0) {
        // final independent verification of all pairs
        vector<Row> rows; rows.push_back(rowF); rows.push_back(rowM);
        for (int x = 0; x < g6; x++) rows.push_back(W[x][chosen[x]]);
        for (size_t u = 0; u < rows.size(); u++) for (size_t v = u; v < rows.size(); v++)
            if (!pairok(rows[u], rows[v], u == v)) {
                fprintf(stderr, "INTERNAL final check failed %zu %zu\n", u, v);
                for (int g = 0; g < NH; g++) fprintf(stderr, " g%d:%d/%d", g, count(rows[u], g, rows[v]), target(rows[u], g, rows[v]));
                fprintf(stderr, "\n"); exit(3); }
        nsol++;
        if (solout) {
            fprintf(solout, "L %lld |", curLine);
            for (int x = 0; x < g6; x++) { const Row& R = W[x][chosen[x]]; for (int i = 0; i < 3; i++) fprintf(solout, " %d", R.R[i]); fprintf(solout, " :"); for (int q = 0; q < NH; q++) fprintf(solout, " %d", R.ph[q]); fprintf(solout, " |"); }
            fprintf(solout, "\n"); fflush(solout);
        }
        return;
    }
    if (bs == 0) return;
    placed[best] = 1;
    for (int idx : L[best]) {
        const Row& Xr = W[best][idx];
        vector<vector<int>> L2(g6); bool dead = false;
        for (int y = 0; y < g6 && !dead; y++) {
            if (placed[y]) continue;
            for (int j : L[y]) {
                if (best >= 3 && y >= 3) { if (y > best && j <= idx) continue; if (y < best && j >= idx) continue; }
                if (pairok(Xr, W[y][j], false)) L2[y].push_back(j);
            }
            if (L2[y].empty()) dead = true;
        }
        if (dead) continue;
        chosen[best] = idx;
        clique(L2, placed);
    }
    placed[best] = 0;
}

static bool readM(FILE* f) {
    int s1, s2; if (fscanf(f, "%d %d", &s1, &s2) != 2) return false;
    rowM.R[0] = 0; rowM.R[1] = s1; rowM.R[2] = s2;
    for (int x = 0; x < NH; x++) if (fscanf(f, "%d", &rowM.ph[x]) != 1) return false;
    return true;
}

int main(int argc, char** argv) {
    string mode = argv[1]; p = atoi(argv[2]); initGroup();
    if (mode == "levelA") { levelA(argv[3]); return 0; }
    if (mode == "search") {
        FILE* f = fopen(argv[3], "r"); if (!f) { perror("levelA file"); return 1; }
        long long from = atoll(argv[4]), to = atoll(argv[5]);
        if (argc > 6) solout = fopen(argv[6], "a");
        long long line = 0, tot = 0, done = 0;
        auto T0 = chrono::steady_clock::now();
        while (readM(f)) {
            if (line >= to) break;
            if (line >= from) {
                curLine = line;
                if (!pairok(rowM, rowM, true) || !pairok(rowF, rowM, false)) { printf("line %lld INVALID levelA\n", line); return 4; }
                auto t0 = chrono::steady_clock::now(); gnodes = 0;
                genAll();
                double tg = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
                nsol = 0; nodesB = 0;
                vector<vector<int>> L(g6); vector<int> placed(g6, 0);
                bool empty = false;
                for (int x = 0; x < g6; x++) { for (int j = 0; j < (int)W[x].size(); j++) L[x].push_back(j); if (L[x].empty()) empty = true; }
                if (!empty) clique(L, placed);
                double tt = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
                printf("line %lld: W %zu %zu %zu %zu gnodes %lld sol %lld nodesB %lld tgen %.3f ttot %.3f\n", line, W[0].size(), W[1].size(), W[2].size(), p >= 3 ? W[3].size() : (size_t)0, gnodes, nsol, nodesB, tg, tt);
                tot += nsol; done++;
            }
            line++;
        }
        double TT = chrono::duration<double>(chrono::steady_clock::now() - T0).count();
        printf("RESULT search p=%d lines %lld..%lld done=%lld solutions=%lld time %.1f\n", p, from, to, done, tot, TT);
        return 0;
    }
    if (mode == "check") {
        // rowsfile: "s1 s2 phM..." then p+1 lines "R0 R1 R2 ph..." (R = -1 for Rf)
        FILE* f = fopen(argv[3], "r"); if (!f || !readM(f)) { printf("read error\n"); return 1; }
        vector<Row> rows; rows.push_back(rowF); rows.push_back(rowM);
        for (int w = 0; w < g6; w++) {
            Row r; r.kind = 2;
            for (int i = 0; i < 3; i++) { if (fscanf(f, "%d", &r.R[i]) != 1) { printf("read error\n"); return 1; } r.F[i] = r.R[i] < 0; }
            for (int x = 0; x < NH; x++) if (fscanf(f, "%d", &r.ph[x]) != 1) { printf("read error\n"); return 1; }
            rows.push_back(r);
        }
        int bad = 0;
        for (size_t u = 0; u < rows.size(); u++) for (size_t v = u; v < rows.size(); v++)
            for (int g = 0; g < NH; g++) { if (u == v && (g == 0 || (rows[u].kind == 0 && C(g) == 0))) continue; if (count(rows[u], g, rows[v]) != target(rows[u], g, rows[v])) bad++; }
        printf("CHECK violations=%d\n", bad);
        return 0;
    }
    return 1;
}
