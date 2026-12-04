// reduce.cpp -- independent class reduction of stage A (c5mixcheck).  Not derived from orbitsA.py / net.py.
// A reading choice is (m, eps, g0, i0, u0, pi):
//   new h' = h^m, j' = j^eps  (theta(a',c') = (m a', eps c'));  new base point mu' = g0.M_0;
//   new R'_0 = old class R_{i0}, rho' = block of mu' in that class;  new base U class = old U_{u0};
//   upsilon'_k (k<3) = block of U_{u0} through Mf'_k = F_{c(g0)+eps k}, i.e. U_{u0,(c(g0)+eps k-c(u0)) mod 3};
//   upsilon'_{3+q} = U_{u0, 3+pi(q)}.
// New row: mu' on R'(g') = theta(g') rho'  -> sigma'_{c(g')} = a(g');  mu' on U'(g',w') = theta(g') upsilon'_{w'}.
// usage: reduce p levelA.txt out
//   union-find with generator readings, then for each component the FULL reading group is applied to its
//   representative; checks that the orbit equals the component.  Writes reps + sizes.
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <string>
#include <unordered_map>
#include <algorithm>
using namespace std;
static int p, NH, V;
static int G(int a, int c) { return ((a % p + p) % p) + p * (((c % 3) + 3) % 3); }
static int ga(int g) { return g % p; } static int gc(int g) { return g / p; }
struct Row { int s[3]; int phi[15]; };
static string key(const Row& r) { string k; if (r.s[0] != 0) k += "BAD"; k += char(r.s[1]); k += char(r.s[2]); for (int x = 0; x < NH; x++) k += char(r.phi[x]); return k; }
static int minv(int m) { for (int t = 1; t < p; t++) if (m * t % p == 1) return t; return -1; }
static Row reread(const Row& r, int m, int eps, int g0, int i0, int u0, const int* pi) {
    int mi = minv(m), ei = (eps == 1 ? 1 : 2);
    // mu' blocks
    int Rb[3]; for (int i = 0; i < 3; i++) Rb[i] = G(ga(g0) + r.s[i], gc(g0) + i);   // R_y, y = g0 + (sig_i,i)
    int y0 = -1; for (int i = 0; i < 3; i++) if (gc(Rb[i]) == i0) y0 = Rb[i];
    Row o; o.s[0] = o.s[1] = o.s[2] = -1;
    for (int i = 0; i < 3; i++) {
        int y = Rb[i]; int da = ga(y) - ga(y0), dc = gc(y) - gc(y0);
        int a2 = ((mi * da) % p + p) % p, c2 = (((ei * dc) % 3) + 3) % 3;
        o.s[c2] = a2;
    }
    // upsilon' inverse map: old w -> new w'
    int winv[8];
    for (int k = 0; k < 3; k++) winv[((gc(g0) + eps * k - gc(u0)) % 3 + 3) % 3] = k;
    for (int q = 0; q < p - 2; q++) winv[3 + pi[q]] = 3 + q;
    for (int x = 0; x < NH; x++) {
        int X = G(ga(g0) + ga(x), gc(g0) + gc(x)); int w = r.phi[x];     // mu' on U_{X,w}
        int da = ga(X) - ga(u0), dc = gc(X) - gc(u0);
        int g2 = G(mi * da, ei * dc);
        o.phi[g2] = winv[w];
    }
    return o;
}
static vector<int> par;
static int find(int x) { while (par[x] != x) { par[x] = par[par[x]]; x = par[x]; } return x; }
int main(int argc, char** argv) {
    p = atoi(argv[1]); NH = 3 * p; V = p + 1;
    FILE* f = fopen(argv[2], "r"); vector<Row> rows; int s1, s2;
    while (fscanf(f, "%d %d", &s1, &s2) == 2) { Row r; r.s[0] = 0; r.s[1] = s1; r.s[2] = s2; for (int x = 0; x < NH; x++) fscanf(f, "%d", &r.phi[x]); rows.push_back(r); }
    int N = rows.size(); unordered_map<string, int> idx; for (int n = 0; n < N; n++) idx[key(rows[n])] = n;
    par.resize(N); for (int n = 0; n < N; n++) par[n] = n;
    int id[8]; for (int q = 0; q < 8; q++) id[q] = q;
    int sw[8] = {1, 0, 2, 3, 4, 5, 6, 7}, cyc[8]; for (int q = 0; q < p - 2; q++) cyc[q] = (q + 1) % (p - 2);
    long long outside = 0, identbad = 0;
    for (int n = 0; n < N; n++) {
        const Row& r = rows[n];
        Row t = reread(r, 1, 1, 0, 0, 0, id); if (key(t) != key(r)) identbad++;
        vector<Row> imgs;
        if (p > 2) imgs.push_back(reread(r, p == 4 ? 3 : 2, 1, 0, 0, 0, id));
        imgs.push_back(reread(r, 1, 2, 0, 0, 0, id));
        imgs.push_back(reread(r, 1, 1, G(1, 0), 0, 0, id));
        imgs.push_back(reread(r, 1, 1, G(0, 1), 0, 0, id));
        imgs.push_back(reread(r, 1, 1, 0, 1, 0, id));
        imgs.push_back(reread(r, 1, 1, 0, 0, G(1, 0), id));
        imgs.push_back(reread(r, 1, 1, 0, 0, G(0, 1), id));
        if (p >= 4) { imgs.push_back(reread(r, 1, 1, 0, 0, 0, sw)); imgs.push_back(reread(r, 1, 1, 0, 0, 0, cyc)); }
        for (auto& im : imgs) { auto it = idx.find(key(im)); if (it == idx.end()) { outside++; continue; }
            int a = find(n), b = find(it->second); if (a != b) par[max(a, b)] = min(a, b); }
    }
    vector<vector<int>> comp(N); for (int n = 0; n < N; n++) comp[find(n)].push_back(n);
    // full group on each representative
    vector<vector<int>> perms; { vector<int> v; for (int q = 0; q < p - 2; q++) v.push_back(q); do perms.push_back(v); while (next_permutation(v.begin(), v.end())); }
    int ncls = 0; long long tot = 0, mismatch = 0, outsideFull = 0;
    FILE* fo = fopen(argv[3], "w"); string sz = string(argv[3]) + ".sizes"; FILE* fs = fopen(sz.c_str(), "w");
    for (int n = 0; n < N; n++) if (!comp[n].empty()) {
        ncls++;
        vector<char> inorb(N, 0); long long osz = 0;
        for (int m = 1; m < p; m++) if (minv(m) > 0) for (int eps = 1; eps <= 2; eps++) for (int g0 = 0; g0 < NH; g0++) for (int i0 = 0; i0 < 3; i0++) for (int u0 = 0; u0 < NH; u0++) for (auto& pv : perms) {
            Row im = reread(rows[n], m, eps, g0, i0, u0, pv.data());
            auto it = idx.find(key(im)); if (it == idx.end()) { outsideFull++; continue; }
            if (!inorb[it->second]) { inorb[it->second] = 1; osz++; }
        }
        for (int q : comp[n]) if (!inorb[q]) mismatch++;
        if (osz != (long long)comp[n].size()) mismatch++;
        tot += osz;
        const Row& r = rows[n]; fprintf(fo, "%d %d", r.s[1], r.s[2]); for (int x = 0; x < NH; x++) fprintf(fo, " %d", r.phi[x]); fprintf(fo, "\n");
        fprintf(fs, "%d %zu\n", n, comp[n].size());
    }
    fclose(fo); fclose(fs);
    // class id of every line
    string cl = string(argv[3]) + ".classof"; FILE* fc = fopen(cl.c_str(), "w"); for (int n = 0; n < N; n++) fprintf(fc, "%d\n", find(n)); fclose(fc);
    printf("REDUCE p=%d N=%d classes=%d sum_orbits=%lld identity_bad=%lld gen_outside=%lld full_outside=%lld orbit_component_mismatch=%lld\n",
           p, N, ncls, tot, identbad, outside, outsideFull, mismatch);
}
