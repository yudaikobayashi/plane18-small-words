// ind.cpp -- independent re-implementation (c5mixcheck) of stage A and stage B of the c5mix row model.
// Written from the geometric derivation only (not from c5mix.cpp / net.py / rowgen2.cpp).
//
// Group H = Z_p x Z_3, element g = (a,c) stored as a + p*c.  V = p+1 values.
// Net blocks (ids): Rf_i -> i (i<3);  R_x -> 3+x;  U_{x,w} -> 3+NH+x*V+w.
// Action of g=(a,c): Rf_i -> Rf_{i+c};  R_x -> R_{g+x};  U_{x,w} -> U_{g+x,w}.
// Base points:  F_0 = {Rf_0,Rf_1,Rf_2} u {U_{x,(-c(x)) mod 3}}  (F_k = j^k F_0, class M_k)
//               M_0 = {R_{(sig_i,i)}} u {U_{x,phi(x)}}         (M_g = g M_0, class M_{c(g)})
//               T_w = {Rf_w if w<3 ... , R_{(r_i,i)} otherwise} u {U_{x,psi(x)}}  (T_{g,w}, class T_g)
// Net condition: two points share 0 blocks (same class) or 3 (different classes).
//
// Modes:
//   ind levelA p out.txt                 -- enumerate stage A (sig1 sig2 phi[NH]) with the generic bitset check
//   ind solve p levelA.txt from to out   -- stage B for lines [from,to); appends one result line per stage-A line
//                                           "n W0 W1 W2 Wf sols"; solutions appended to out.sol
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#include <string>
#include <algorithm>
#include <unordered_map>
#include <chrono>
using namespace std;
typedef unsigned long long u64;
typedef unsigned __int128 u128;

static int p, NH, V, NB;
static int gadd(int g, int h) { int a = (g % p + h % p) % p, c = (g / p + h / p) % 3; return a + p * c; }
static int gneg(int g) { int a = (p - g % p) % p, c = (3 - g / p) % 3; return a + p * c; }
static int ga(int g) { return g % p; }
static int gc(int g) { return g / p; }
static int G(int a, int c) { return ((a % p + p) % p) + p * (((c % 3) + 3) % 3); }

struct BS { u64 w[2]; };
static inline void bset(BS& s, int b) { s.w[b >> 6] |= 1ULL << (b & 63); }
static inline int bcommon(const BS& x, const BS& y) { return __builtin_popcountll(x.w[0] & y.w[0]) + __builtin_popcountll(x.w[1] & y.w[1]); }

static int actb(int g, int b) {
    if (b < 3) return (b + gc(g)) % 3;
    if (b < 3 + NH) return 3 + gadd(g, b - 3);
    int t = b - 3 - NH, x = t / V, w = t % V;
    return 3 + NH + gadd(g, x) * V + w;
}
static int blockclass(int b) {   // 0..2 = R_i, 3+x = U_x
    if (b < 3) return b;
    if (b < 3 + NH) return gc(b - 3);
    return 3 + (b - 3 - NH) / V;
}
struct Pt { vector<int> blocks; int cls; };  // cls: 0..2 = M_k, 3+g = T_g
static BS mkbs(const vector<int>& bl) { BS s{{0, 0}}; for (int b : bl) bset(s, b); return s; }
static Pt actp(int g, const Pt& P) {
    Pt Q; for (int b : P.blocks) Q.blocks.push_back(actb(g, b));
    if (P.cls < 3) Q.cls = (P.cls + gc(g)) % 3; else Q.cls = 3 + gadd(g, P.cls - 3);
    return Q;
}
// one block per block class?
static bool oneperclass(const Pt& P) {
    vector<int> cnt(3 + NH, 0); for (int b : P.blocks) cnt[blockclass(b)]++;
    for (int k = 0; k < 3 + NH; k++) if (cnt[k] != 1) return false;
    return (int)P.blocks.size() == 3 + NH;
}
static Pt baseF() { Pt P; P.cls = 0; for (int i = 0; i < 3; i++) P.blocks.push_back(i);
    for (int x = 0; x < NH; x++) P.blocks.push_back(3 + NH + x * V + ((3 - gc(x)) % 3)); return P; }
static Pt baseM(int s1, int s2, const int* phi) { Pt P; P.cls = 0; int sg[3] = {0, s1, s2};
    for (int i = 0; i < 3; i++) P.blocks.push_back(3 + G(sg[i], i));
    for (int x = 0; x < NH; x++) P.blocks.push_back(3 + NH + x * V + phi[x]); return P; }
struct TRow { int r[3]; int psi[15]; };  // r[i] = -1 means Rf_i
static Pt baseT(const TRow& t) { Pt P; P.cls = 3; for (int i = 0; i < 3; i++) P.blocks.push_back(t.r[i] < 0 ? i : 3 + G(t.r[i], i));
    for (int x = 0; x < NH; x++) P.blocks.push_back(3 + NH + x * V + t.psi[x]); return P; }
static int target(const Pt& X, const Pt& Y) { return X.cls == Y.cls ? 0 : 3; }

// generic check of a whole set of base points: all g-images, all pairs.
static bool fullcheck(const vector<Pt>& bases, bool distinctF) {
    vector<Pt> all; vector<BS> bs;
    for (size_t u = 0; u < bases.size(); u++) {
        int ng = (u == 0 && distinctF) ? 3 : NH;   // F_0 orbit: j^k only (h fixes F)
        for (int k = 0; k < ng; k++) { int g = (u == 0 && distinctF) ? G(0, k) : k; all.push_back(actp(g, bases[u])); }
    }
    for (auto& P : all) { if (!oneperclass(P)) return false; bs.push_back(mkbs(P.blocks)); }
    for (size_t u = 0; u < all.size(); u++) for (size_t v = u + 1; v < all.size(); v++)
        if (bcommon(bs[u], bs[v]) != target(all[u], all[v])) return false;
    return true;
}

// ---------------- stage A ----------------
static void stageA(const char* fn) {
    FILE* f = fopen(fn, "w");
    vector<vector<int>> perms[3];
    for (int c = 0; c < 3; c++) {
        vector<int> vals; for (int v = 0; v < V; v++) if (v != (3 - c) % 3) vals.push_back(v);
        // phi on coset c must be injective (M_0 vs h^a M_0 share 0) -> all injections Z_p -> vals; |vals| = p
        sort(vals.begin(), vals.end());
        do perms[c].push_back(vals); while (next_permutation(vals.begin(), vals.end()));
    }
    Pt F0 = baseF();
    vector<Pt> Fk; vector<BS> FkB; for (int k = 0; k < 3; k++) { Fk.push_back(actp(G(0, k), F0)); FkB.push_back(mkbs(Fk.back().blocks)); }
    long long n = 0;
    int phi[15];
    for (int s1 = 0; s1 < p; s1++) for (int s2 = 0; s2 < p; s2++)
    for (auto& A0 : perms[0]) for (auto& A1 : perms[1]) for (auto& A2 : perms[2]) {
        const vector<int>* AA[3] = {&A0, &A1, &A2};
        for (int c = 0; c < 3; c++) for (int a = 0; a < p; a++) phi[G(a, c)] = (*AA[c])[a];
        Pt M = baseM(s1, s2, phi); BS MB = mkbs(M.blocks);
        bool ok = true;
        for (int k = 0; k < 3 && ok; k++) if (bcommon(FkB[k], MB) != (k == 0 ? 0 : 3)) ok = false;
        for (int g = 1; g < NH && ok; g++) { Pt Mg = actp(g, M); if (bcommon(MB, mkbs(Mg.blocks)) != target(M, Mg)) ok = false; }
        if (!ok) continue;
        n++;
        fprintf(f, "%d %d", s1, s2); for (int x = 0; x < NH; x++) fprintf(f, " %d", phi[x]); fprintf(f, "\n");
    }
    fclose(f);
    printf("STAGEA p=%d count=%lld\n", p, n);
}

// ---------------- stage B: candidates by coset meet-in-the-middle ----------------
// key fields (4 bits each): crossM[g] (NH), autoSame[a] a=1..p-1, F[k] (3)
static int NF;  // number of fields
static int s1g, s2g; static int phiG[15];
static inline u128 fld(int i, u128 v) { return v << (4 * i); }
static int fid_cross(int g) { return g; }
static int fid_auto(int a) { return NH + a - 1; }
static int fid_F(int k) { return NH + (p - 1) + k; }

struct Cand { TRow t; };
static vector<TRow> candT[4];

static u128 packvec(const int* v) { u128 r = 0; for (int i = 0; i < NF; i++) r |= fld(i, (u128)v[i]); return r; }
static bool leq(const int* v, const int* t) { for (int i = 0; i < NF; i++) if (v[i] > t[i]) return false; return true; }
struct H128 { size_t operator()(const u128& x) const { u64 a = (u64)x, b = (u64)(x >> 64); return a * 0x9E3779B97F4A7C15ULL ^ (b + 0x7F4A7C159E3779B9ULL) * 0xC2B2AE3D27D4EB4FULL; } };

static void gencands(int w) {
    candT[w].clear();
    int tgt[64];
    for (int g = 0; g < NH; g++) tgt[fid_cross(g)] = 3;
    for (int a = 1; a < p; a++) tgt[fid_auto(a)] = 3 - (w < 3 ? 1 : 0);
    for (int k = 0; k < 3; k++) tgt[fid_F(k)] = 3 - (w < 3 ? 1 : 0);
    int sig[3] = {0, s1g, s2g};
    // per-coset valid psi_c
    int npsi = 1; for (int a = 0; a < p; a++) npsi *= V;
    vector<vector<int>> vec[3]; vector<vector<int>> val[3];
    for (int c = 0; c < 3; c++) {
        for (int code = 0; code < npsi; code++) {
            int ps[8]; int t = code; for (int a = 0; a < p; a++) { ps[a] = t % V; t /= V; }
            vector<int> v(NF, 0);
            for (int g = 0; g < NH; g++) {            // T vs M_g: psi(y) == phi(y-g), y in coset c
                int cnt = 0;
                for (int ay = 0; ay < p; ay++) { int y = G(ay, c); int x = gadd(y, gneg(g)); if (ps[ay] == phiG[x]) cnt++; }
                v[fid_cross(g)] = cnt;
            }
            for (int a = 1; a < p; a++) { int cnt = 0; for (int ay = 0; ay < p; ay++) if (ps[ay] == ps[((ay - a) % p + p) % p]) cnt++; v[fid_auto(a)] = cnt; }
            for (int k = 0; k < 3; k++) { int cnt = 0; for (int ay = 0; ay < p; ay++) if (ps[ay] == ((k - c) % 3 + 3) % 3) cnt++; v[fid_F(k)] = cnt; }
            if (!leq(v.data(), tgt)) continue;
            vec[c].push_back(v); val[c].push_back(vector<int>(ps, ps + p));
        }
    }
    // r choices
    vector<vector<int>> rch; vector<vector<int>> rvec;
    {
        int fr[3], nf = 0; for (int i = 0; i < 3; i++) if (!(w < 3 && i == w)) fr[nf++] = i;
        int tot = 1; for (int q = 0; q < nf; q++) tot *= p;
        for (int code = 0; code < tot; code++) {
            int r[3] = {-1, -1, -1}; int t = code; for (int q = 0; q < nf; q++) { r[fr[q]] = t % p; t /= p; }
            vector<int> v(NF, 0);
            for (int g = 0; g < NH; g++) { int cnt = 0;
                // T on R_{(r_i,i)}, M_g on R_{(a+sig_{i'}, i'+c)}
                for (int i = 0; i < 3; i++) if (r[i] >= 0) { int ip = ((i - gc(g)) % 3 + 3) % 3; if (r[i] == (ga(g) + sig[ip]) % p) cnt++; }
                v[fid_cross(g)] = cnt; }
            if (!leq(v.data(), tgt)) continue;
            rch.push_back(vector<int>(r, r + 3)); rvec.push_back(v);
        }
    }
    // packed 4-bit fields; overflow test: field + (7 - tgt) must stay < 8
    u128 addm = 0, high = 0, T = packvec(tgt);
    for (int q = 0; q < NF; q++) { addm |= fld(q, (u128)(7 - tgt[q])); high |= fld(q, (u128)8); }
    vector<u128> P0, P1, P2, PR;
    for (auto& v : vec[0]) P0.push_back(packvec(v.data()));
    for (auto& v : vec[1]) P1.push_back(packvec(v.data()));
    for (auto& v : vec[2]) P2.push_back(packvec(v.data()));
    for (auto& v : rvec) PR.push_back(packvec(v.data()));
    // side B: (psi_2, r)
    unordered_map<u128, vector<pair<int, int>>, H128> HB;
    HB.reserve(vec[2].size() * rch.size() / 4 + 16);
    for (size_t i2 = 0; i2 < P2.size(); i2++) for (size_t ir = 0; ir < PR.size(); ir++) {
        u128 sm = P2[i2] + PR[ir];
        if ((sm + addm) & high) continue;
        HB[sm].push_back({(int)i2, (int)ir});
    }
    // side A: psi_0 x psi_1
    for (size_t i0 = 0; i0 < P0.size(); i0++) for (size_t i1 = 0; i1 < P1.size(); i1++) {
        u128 sm = P0[i0] + P1[i1];
        if ((sm + addm) & high) continue;
        auto it = HB.find(T - sm);
        if (it == HB.end()) continue;
        for (auto& pr : it->second) {
            TRow t; for (int i = 0; i < 3; i++) t.r[i] = rch[pr.second][i];
            const vector<int>* PS[3] = {&val[0][i0], &val[1][i1], &val[2][pr.first]};
            for (int c = 0; c < 3; c++) for (int a = 0; a < p; a++) t.psi[G(a, c)] = (*PS[c])[a];
            // cross-coset autocorrelation g = (a,1) (g=(a,2) is the inverse): count = 3
            bool good = true;
            for (int a = 0; a < p && good; a++) {
                int g = G(a, 1), cnt = 0;
                for (int y = 0; y < NH; y++) if (t.psi[y] == t.psi[gadd(y, gneg(g))]) cnt++;
                // R part: T on R_{(r_i,i)}, gT on R_{(a+r_{i'}, i'+1)}
                for (int i = 0; i < 3; i++) { int ip = (i + 2) % 3; if (t.r[i] >= 0 && t.r[ip] >= 0 && t.r[i] == (a + t.r[ip]) % p) cnt++; }
                if (cnt != 3) good = false;
            }
            if (good) candT[w].push_back(t);
        }
    }
}

// pair check between two T base rows X (type wx) and g.Y: 0 if g = e, else 3
static bool tpair(const TRow& X, const TRow& Y) {
    for (int g = 0; g < NH; g++) {
        int a = ga(g), c = gc(g), cnt = 0;
        for (int i = 0; i < 3; i++) {
            int ip = ((i - c) % 3 + 3) % 3;
            if (X.r[i] < 0 && Y.r[ip] < 0) cnt++;
            else if (X.r[i] >= 0 && Y.r[ip] >= 0 && X.r[i] == (a + Y.r[ip]) % p) cnt++;
        }
        for (int y = 0; y < NH; y++) if (X.psi[y] == Y.psi[gadd(y, gneg(g))]) cnt++;
        if (cnt != (g == 0 ? 0 : 3)) return false;
    }
    return true;
}

static long long nsol; static FILE* solf; static long long curline;
static Pt PF, PM;
static vector<TRow> chosen;
static void rec(int slot, vector<vector<int>>& L) {
    // slots: 0,1,2 = types 0..2, 3.. = free rows (increasing index)
    int nslots = V;
    if (slot == nslots) {
        vector<Pt> bases = {PF, PM}; for (auto& t : chosen) bases.push_back(baseT(t));
        if (!fullcheck(bases, true)) { fprintf(stderr, "INTERNAL: solution fails full check\n"); exit(3); }
        nsol++;
        if (solf) { fprintf(solf, "L %lld |", curline); for (auto& t : chosen) { for (int i = 0; i < 3; i++) fprintf(solf, " %d", t.r[i]); fprintf(solf, " :"); for (int x = 0; x < NH; x++) fprintf(solf, " %d", t.psi[x]); fprintf(solf, " |"); } fprintf(solf, "\n"); fflush(solf); }
        return;
    }
    int type = slot < 3 ? slot : 3;
    for (size_t q = 0; q < L[slot].size(); q++) {
        int idx = L[slot][q];
        const TRow& X = candT[type][idx];
        vector<vector<int>> L2(L.size()); bool dead = false;
        for (int s2 = slot + 1; s2 < nslots && !dead; s2++) {
            int ty2 = s2 < 3 ? s2 : 3;
            for (int j : L[s2]) {
                if (!getenv("NOSB") && type == 3 && ty2 == 3 && j <= idx) continue;
                if (tpair(X, candT[ty2][j])) L2[s2].push_back(j);
            }
            if (L2[s2].empty()) dead = true;
        }
        if (dead) continue;
        chosen.push_back(X); rec(slot + 1, L2); chosen.pop_back();
    }
}

int main(int argc, char** argv) {
    string mode = argv[1]; p = atoi(argv[2]); NH = 3 * p; V = p + 1; NB = 3 + NH + NH * V; NF = NH + (p - 1) + 3;
    if (NB > 128 || NF * 4 > 128) { printf("too large\n"); return 1; }
    if (mode == "levelA") { stageA(argv[3]); return 0; }
    if (mode == "solve") {
        FILE* f = fopen(argv[3], "r"); long long from = atoll(argv[4]), to = atoll(argv[5]);
        string out = argv[6]; FILE* fo = fopen(out.c_str(), "w"); solf = fopen((out + ".sol").c_str(), "w");
        long long line = 0, tot = 0; auto T0 = chrono::steady_clock::now();
        int s1, s2;
        while (fscanf(f, "%d %d", &s1, &s2) == 2) {
            for (int x = 0; x < NH; x++) if (fscanf(f, "%d", &phiG[x]) != 1) return 5;
            if (line >= to) break;
            if (line >= from) {
                curline = line; s1g = s1; s2g = s2;
                PF = baseF(); PM = baseM(s1, s2, phiG);
                if (!fullcheck({PF, PM}, true)) { fprintf(fo, "%lld INVALID\n", line); fflush(fo); line++; continue; }
                size_t W[4] = {0, 0, 0, 0}; bool empty = false, emptyR = false; int ntypes = (p >= 3) ? 4 : 3;
                for (int w = 0; w < 4; w++) candT[w].clear();
                for (int w = 0; w < ntypes && !empty; w++) {
                    gencands(w); W[w] = candT[w].size();
                    if (W[w] == 0 && !getenv("ALLTYPES")) empty = true; if (W[w] == 0) emptyR = true;
                    if (w == 3 && (int)W[3] < p - 2) empty = true;
                }
                // verify every candidate generically (T vs F_k, M_g, and its own orbit)
                for (int w = 0; w < ntypes; w++) for (auto& t : candT[w]) {
                    Pt T = baseT(t);
                    if (!fullcheck({PF, PM, T}, true)) { fprintf(stderr, "INTERNAL: candidate fails generic check line %lld w %d\n", line, w); exit(4); }
                }
                nsol = 0;
                if (!empty && !emptyR) {
                    vector<vector<int>> L(V);
                    for (int s = 0; s < V; s++) { int ty = s < 3 ? s : 3; for (size_t q = 0; q < candT[ty].size(); q++) L[s].push_back((int)q); }
                    rec(0, L);
                }
                fprintf(fo, "%lld %zu %zu %zu %zu %lld\n", line, W[0], W[1], W[2], W[3], nsol); fflush(fo);
                tot += nsol;
            }
            line++;
        }
        fprintf(fo, "DONE %lld %lld sols %lld time %.1f\n", from, to, tot, chrono::duration<double>(chrono::steady_clock::now() - T0).count());
        fclose(fo); if (solf) fclose(solf);
        return 0;
    }
    return 1;
}
