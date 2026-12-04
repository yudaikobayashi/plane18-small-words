// 7:3, t of subplane type (Fix(t) = PG(2,3), f = 13).  Fixed-row block search (o21.md H5).
// Rows = 13 fixed lines (lines of PG(2,3)), 12 column 3-cycle blocks.
// Row type S1: blocks {2,1,1,1} (norm 7);  S2: 3 at a fixed point c(i) not on line i, blocks {1,1,1,1} (norm 4).
// dot(a_i, a_k) = 2 - e_ik - e_ki, e_ik = [i in S2 and c(i) on line k].  c injective.
// Block constraints: sum_i a_i(b)^2 <= 7;  for each fixed point Q: sum_{i on Q} a_i(b) + 3 a_{c^-1 Q}(b) <= 7.
// Symmetry: blocks normalised (introduced consecutively); line 0 is S2 with c(0) = a fixed point not on it
// (valid when at least one S2 row exists; |S2| >= 3 is forced by the block square bound, see o21.md).
// Output: number of complete solutions (no isomorphism rejection beyond the above), and the (B,c) patterns found.
#include <bits/stdc++.h>
using namespace std;
const int NB = 12, NL = 13;
int pts[13][3], lns[13][3]; bool inc[13][13]; // inc[line][point]
vector<array<int8_t,NB>> S1v, S2v;
array<int8_t,NB> A[NL]; int typ[NL], cc[NL]; bool usedpt[13];
long long nodes = 0, sols = 0; set<vector<int>> patterns;
int colsq[NB], ptsum[13][NB];
int dotv(const array<int8_t,NB>&a, const array<int8_t,NB>&b){int s=0;for(int i=0;i<NB;i++)s+=a[i]*b[i];return s;}
bool place(int i, const array<int8_t,NB>&v, int sign){
    bool ok = true;
    for (int b = 0; b < NB; b++) if (v[b]) {
        colsq[b] += sign * v[b] * v[b]; if (colsq[b] > 7) ok = false;
        for (int q = 0; q < 13; q++) if (inc[i][q]) { ptsum[q][b] += sign * v[b]; if (ptsum[q][b] > 7) ok = false; }
        if (typ[i] == 1) { ptsum[cc[i]][b] += sign * 3 * v[b]; if (ptsum[cc[i]][b] > 7) ok = false; }
    }
    return ok;
}
void dfs(int i, int used){
    nodes++;
    if (i == NL) { sols++; vector<int> p; for (int k = 0; k < NL; k++) p.push_back(typ[k] ? cc[k] : -1); patterns.insert(p); return; }
    for (int t = 0; t < 2; t++) {
        if (i == 0 && t == 0) continue;
        vector<int> cs; if (t == 0) cs.push_back(-1); else for (int q = 0; q < 13; q++) if (!inc[i][q] && !usedpt[q]) cs.push_back(q);
        if (i == 0) { cs.clear(); for (int q = 0; q < 13; q++) if (!inc[0][q]) { cs.push_back(q); break; } }
        for (int c : cs) {
            typ[i] = t; cc[i] = c;
            int need[NL];
            for (int k = 0; k < i; k++) {
                int e1 = (t == 1 && inc[k][c]) ? 1 : 0;
                int e2 = (typ[k] == 1 && inc[i][cc[k]]) ? 1 : 0;
                need[k] = 2 - e1 - e2;
            }
            const auto &L = t ? S2v : S1v;
            for (auto &v : L) {
                // consecutive block introduction
                int nu = used; bool okb = true;
                for (int b = 0; b < NB; b++) if (v[b] && b >= used) { if (b != nu) { okb = false; break; } nu++; }
                if (!okb) continue;
                bool ok = true;
                for (int k = 0; k < i && ok; k++) if (dotv(v, A[k]) != need[k]) ok = false;
                if (!ok) continue;
                if (t) usedpt[c] = true;
                if (place(i, v, +1)) { A[i] = v; dfs(i + 1, nu); }
                place(i, v, -1);
                if (t) usedpt[c] = false;
            }
        }
    }
}
int main(){
    // PG(2,3): normalised vectors over F3
    int np = 0;
    for (int x = 0; x < 3; x++) for (int y = 0; y < 3; y++) for (int z = 0; z < 3; z++) {
        int v[3] = {x, y, z}; int f = -1; for (int k = 0; k < 3; k++) if (v[k]) { f = k; break; }
        if (f < 0 || v[f] != 1) continue; for (int k = 0; k < 3; k++) { pts[np][k] = v[k]; lns[np][k] = v[k]; } np++; }
    for (int l = 0; l < 13; l++) for (int q = 0; q < 13; q++) inc[l][q] = (lns[l][0]*pts[q][0] + lns[l][1]*pts[q][1] + lns[l][2]*pts[q][2]) % 3 == 0;
    for (int t = 0; t < NB; t++) for (int m = 0; m < (1 << NB); m++) if (!(m >> t & 1) && __builtin_popcount(m) == 3) {
        array<int8_t,NB> v{}; v[t] = 2; for (int b = 0; b < NB; b++) if (m >> b & 1) v[b] = 1; S1v.push_back(v); }
    for (int m = 0; m < (1 << NB); m++) if (__builtin_popcount(m) == 4) { array<int8_t,NB> v{}; for (int b = 0; b < NB; b++) if (m >> b & 1) v[b] = 1; S2v.push_back(v); }
    fprintf(stderr, "S1 %zu S2 %zu\n", S1v.size(), S2v.size());
    dfs(0, 0);
    printf("nodes %lld solutions %lld patterns %zu\n", nodes, sols, patterns.size());
    for (auto &p : patterns) { for (int x : p) printf("%d ", x); printf("\n"); }
}
