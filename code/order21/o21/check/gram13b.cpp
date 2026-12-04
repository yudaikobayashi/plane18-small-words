// Task 1a: independent re-enumeration of the subplane-type Gram configurations (o21.md H7), replacing o21/gram13.cpp.
// Differences from gram13.cpp:
//  * PG(2,3) is the cyclic model (points Z13, lines L_h = D + h, D = {0,1,3,9}), not coordinates;
//  * the collineation group (5616) is computed by backtracking over point permutations preserving collinearity;
//  * search order: first the set S2 (one representative per orbit of the group on line subsets), then all
//    injections c: S2 -> points with c(i) not on L_i (no further symmetry breaking);
//  * exact rational Gram-Schmidt (int128 fractions), S1 lines first, then the S2 lines; prune when not PSD.
// Condition (H7): M_ii = 7 (S1) / 4 (S2), M_ik = 2 - [c(i) on L_k] - [c(k) on L_i]; M PSD and rank <= 12.
// Output: per S2-orbit counts, total configurations T, the "flagged" count sum |S2| (= 117 * gram13 count),
// and the classes modulo the group (canonical form = lexicographically least image).
#include <bits/stdc++.h>
using namespace std;
typedef __int128 I;
I gcdI(I a, I b) { if (a < 0) a = -a; if (b < 0) b = -b; while (b) { I t = a % b; a = b; b = t; } return a; }
struct Q { I n, d; };
Q mk(I n, I d) { if (d < 0) { n = -n; d = -d; } I g = gcdI(n, d); if (g == 0) g = 1; return {n / g, d / g}; }
Q add(Q a, Q b) { return mk(a.n * b.d + b.n * a.d, a.d * b.d); }
Q sub(Q a, Q b) { return mk(a.n * b.d - b.n * a.d, a.d * b.d); }
Q mul(Q a, Q b) { return mk(a.n * b.n, a.d * b.d); }
Q dvd(Q a, Q b) { return mk(a.n * b.d, a.d * b.n); }
int inc[13][13]; // inc[line][point]
vector<array<int, 13>> GP, GL;
int perm_[13]; bool usedp[13];
bool coll(int a, int b, int c) { for (int h = 0; h < 13; h++) if (inc[h][a] && inc[h][b] && inc[h][c]) return true; return false; }
void grp(int k) {
    if (k == 13) { array<int, 13> p; for (int i = 0; i < 13; i++) p[i] = perm_[i]; GP.push_back(p); return; }
    for (int x = 0; x < 13; x++) if (!usedp[x]) {
        bool ok = true;
        for (int a = 0; a < k && ok; a++) for (int b = a + 1; b < k && ok; b++)
            if (coll(a, b, k) != coll(perm_[a], perm_[b], x)) ok = false;
        if (!ok) continue;
        perm_[k] = x; usedp[x] = true; grp(k + 1); usedp[x] = false;
    }
}
// search state
vector<int> order_;     // lines in processing order
int cc[13];             // c(i) or -1
bool inS2[13];
int Mik(int i, int k) {
    if (i == k) return inS2[i] ? 4 : 7;
    int v = 2; if (cc[i] >= 0 && inc[k][cc[i]]) v--; if (cc[k] >= 0 && inc[i][cc[k]]) v--; return v;
}
// Fraction-free (Bareiss / Sylvester identity) incremental elimination, all integers (int128, minors of a 13x13
// matrix with rows of norm <= 10: |minor| < 10^13, products < 10^26, no overflow).
// N_t(x,y) = det of the Gram on (B_t + x) x (B_t + y), B_t = first t basis vectors, D_t = det Gram(B_t), D_0 = 1:
// N_{t+1}(x,y) = (D_{t+1} N_t(x,y) - N_t(x,b) N_t(b,y)) / D_t, b = b_{t+1}, D_{t+1} = N_t(b,b) (exact division).
// Schur complement after B_r: S(x,y) = N_r(x,y)/D_r.  PSD + rank conditions for the new vector v:
// S(v,v) >= 0, S(v,y) = 0 for every earlier non-basis y; S(v,v) > 0 -> v joins the basis (rank + 1).
long long NR, nodes; vector<array<int, 13>> found;
I Brow[13][13]; I Dd[14]; int basis[13]; int rnk; bool isb[13];
bool addvec(int pos) {
    int v = order_[pos]; I n[13]; // n[y] = N_t(v, y) for y processed (by line index) and y = v
    for (int p = 0; p <= pos; p++) { int y = order_[p]; n[y] = Mik(v, y); }
    I save[13][13]; // n_t values for t < rnk, to store Brow[t][v]
    for (int t = 0; t < rnk; t++) {
        int b = basis[t];
        for (int p = 0; p <= pos; p++) save[t][order_[p]] = n[order_[p]];
        I nb = n[b];
        for (int p = 0; p <= pos; p++) { int y = order_[p];
            I by = (y == v) ? nb : Brow[t][y];
            I num = Dd[t + 1] * n[y] - nb * by;
            if (num % Dd[t] != 0) { fprintf(stderr, "non-exact division\n"); exit(1); }
            n[y] = num / Dd[t]; }
    }
    for (int p = 0; p < pos; p++) { int y = order_[p]; if (!isb[y] && n[y] != 0) return false; }
    if (n[v] < 0) return false;
    for (int t = 0; t < rnk; t++) Brow[t][v] = save[t][basis[t]];   // N_t(b_{t+1}, v) = N_t(v, b_{t+1})
    if (n[v] > 0) {
        if (rnk == 12) return false;
        for (int p = 0; p <= pos; p++) Brow[rnk][order_[p]] = n[order_[p]];
        Dd[rnk + 1] = n[v]; basis[rnk] = v; isb[v] = true; rnk++;
    } else isb[v] = false;
    return true;
}
bool usedc[13];
void dfs(int pos) {
    nodes++;
    if (pos == 13) { NR++; array<int, 13> f; for (int i = 0; i < 13; i++) f[i] = cc[i]; found.push_back(f); return; }
    int i = order_[pos];
    vector<int> opts; if (!inS2[i]) opts.push_back(-1); else for (int q = 0; q < 13; q++) if (!inc[i][q] && !usedc[q]) opts.push_back(q);
    for (int q : opts) {
        cc[i] = q; if (q >= 0) usedc[q] = true;
        int r0 = rnk;
        if (addvec(pos)) dfs(pos + 1);
        if (rnk > r0) { rnk--; isb[i] = false; }
        if (q >= 0) usedc[q] = false; cc[i] = -1;
    }
}
array<int, 13> canon(const array<int, 13>& f) {
    array<int, 13> best; best.fill(99);
    for (size_t g = 0; g < GP.size(); g++) {
        array<int, 13> d; d.fill(-1);
        for (int i = 0; i < 13; i++) if (f[i] >= 0) d[GL[g][i]] = GP[g][f[i]];
        if (d < best) best = d;
    }
    return best;
}
int main(int argc, char** argv) {
    int D[4] = {0, 1, 3, 9};
    for (int h = 0; h < 13; h++) for (int k = 0; k < 4; k++) inc[h][(h + D[k]) % 13] = 1;
    grp(0); printf("group order %zu\n", GP.size());
    for (auto& p : GP) { array<int, 13> l;
        for (int h = 0; h < 13; h++) { int a = -1;
            for (int m = 0; m < 13; m++) { bool ok = true; for (int q = 0; q < 13; q++) if (inc[h][q] && !inc[m][p[q]]) ok = false; if (ok) a = m; }
            l[h] = a; }
        GL.push_back(l); }
    // orbit representatives of line subsets
    map<int, int> orbitsize; // rep mask -> orbit size
    vector<int> seen(1 << 13, 0);
    for (int m = 1; m < (1 << 13); m++) if (!seen[m]) {
        set<int> orb; for (auto& l : GL) { int x = 0; for (int h = 0; h < 13; h++) if (m >> h & 1) x |= 1 << l[h]; orb.insert(x); }
        for (int x : orb) seen[x] = 1; orbitsize[m] = orb.size();
    }
    printf("S2 orbits (nonempty) %zu\n", orbitsize.size());
    long long T = 0, flagged = 0, totnodes = 0; map<array<int, 13>, long long> classes; // canon -> count among reps
    for (auto& [m, os] : orbitsize) {
        order_.clear(); for (int h = 0; h < 13; h++) { inS2[h] = m >> h & 1; cc[h] = -1; usedc[h] = false; isb[h] = false; }
        for (int h = 0; h < 13; h++) if (!inS2[h]) order_.push_back(h);
        for (int h = 0; h < 13; h++) if (inS2[h]) order_.push_back(h);
        rnk = 0; Dd[0] = 1; NR = 0; nodes = 0; found.clear();
        dfs(0);
        int sz = __builtin_popcount(m);
        T += (long long)os * NR; flagged += (long long)os * NR * sz; totnodes += nodes;
        for (auto& f : found) classes[canon(f)]++;
        if (NR) printf("S2 rep mask %d |S2|=%d orbit %d configs %lld nodes %lld\n", m, sz, os, NR, nodes);
    }
    printf("total configurations %lld  flagged %lld  flagged/117 = %lld (rem %lld)  nodes %lld\n", T, flagged, flagged / 117, flagged % 117, totnodes);
    printf("classes %zu\n", classes.size());
    // orbit sizes of the classes and per-class normalized counts
    long long chk = 0;
    for (auto& [c, n] : classes) {
        set<array<int, 13>> orb;
        for (size_t g = 0; g < GP.size(); g++) { array<int, 13> d; d.fill(-1); for (int i = 0; i < 13; i++) if (c[i] >= 0) d[GL[g][i]] = GP[g][c[i]]; orb.insert(d); }
        int s2 = 0; for (int i = 0; i < 13; i++) s2 += c[i] >= 0;
        chk += (long long)orb.size() * s2;
        printf("CLASS"); for (int x : c) printf(" %d", x); printf(" | |S2|=%d orbit=%zu\n", s2, orb.size());
    }
    printf("sum over classes of orbit*|S2| = %lld  (/117 = %lld rem %lld)\n", chk, chk / 117, chk % 117);
}
