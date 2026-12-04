// Subplane type (o21.md H7): exhaustive search of (B, c) such that the Gram matrix
//   M_ii = 7 (S1) / 4 (S2), M_ik = 2 - e_ik - e_ki,  e_ik = [c(i) defined and c(i) on line k]
// is PSD of rank <= 12 (13 block vectors live in R^12).  c is injective, c(i) not on line i.
// Incremental Cholesky with rank tracking (double, tol 1e-7).  Symmetry: none used except that B is nonempty
// (|B| >= 3, H7) so line 0 may be taken in B with c(0) = the first point off line 0 (PGL(3,3) is transitive on
// antiflags).  Output: number of complete configurations, nodes.
#include <bits/stdc++.h>
using namespace std;
int inc_[13][13]; int c[13]; bool used[13];
double crd[13][13]; bool isbasis[13]; int rnk = 0; int bidx[13]; // coordinates of vector i in basis (dim rnk)
long long nodes = 0, sols = 0; double TOL = 1e-7;
int Mik(int i, int k) {
    if (i == k) return c[i] >= 0 ? 4 : 7;
    int v = 2; if (c[i] >= 0 && inc_[k][c[i]]) v--; if (c[k] >= 0 && inc_[i][c[k]]) v--; return v;
}
vector<vector<int>> found;
void dfs(int i) {
    nodes++;
    if (i == 13) { if (rnk <= 12) { sols++; found.push_back(vector<int>(c, c + 13)); } return; }
    vector<int> opts; if (i == 0) { for (int q = 0; q < 13; q++) if (!inc_[0][q]) { opts.push_back(q); break; } }
    else { opts.push_back(-1); for (int q = 0; q < 13; q++) if (!inc_[i][q] && !used[q]) opts.push_back(q); }
    for (int q : opts) {
        c[i] = q; if (q >= 0) used[q] = true;
        // coordinates of v_i w.r.t. the orthonormal basis built so far
        double x[13]; int r = rnk; bool ok = true;
        // basis vectors are some earlier vectors b_0..b_{r-1} with lower-triangular coords
        for (int t = 0; t < r; t++) {
            int k = bidx[t]; double s = Mik(i, k);
            for (int u = 0; u < t; u++) s -= x[u] * crd[k][u];
            x[t] = s / crd[k][t];
        }
        // consistency with non-basis earlier vectors
        for (int k = 0; k < i && ok; k++) if (!isbasis[k]) {
            double s = 0; for (int u = 0; u < r; u++) s += x[u] * crd[k][u];
            if (fabs(s - Mik(i, k)) > 1e-6) ok = false;
        }
        double res = Mik(i, i); for (int u = 0; u < r; u++) res -= x[u] * x[u];
        if (ok && res < -TOL) ok = false;
        if (ok) {
            for (int u = 0; u < r; u++) crd[i][u] = x[u];
            for (int u = r; u < 13; u++) crd[i][u] = 0;
            if (res > TOL) {
                if (r + 1 <= 12 || i < 12) { crd[i][r] = sqrt(res); isbasis[i] = true; bidx[r] = i; rnk++; if (rnk <= 12) dfs(i + 1); rnk--; isbasis[i] = false; }
            } else { isbasis[i] = false; dfs(i + 1); }
        }
        if (q >= 0) used[q] = false; c[i] = -1;
    }
}
int main() {
    int pts[13][3], np = 0;
    for (int x = 0; x < 3; x++) for (int y = 0; y < 3; y++) for (int z = 0; z < 3; z++) {
        int v[3] = {x, y, z}; int f = -1; for (int k = 0; k < 3; k++) if (v[k]) { f = k; break; }
        if (f < 0 || v[f] != 1) continue; for (int k = 0; k < 3; k++) pts[np][k] = v[k]; np++; }
    for (int l = 0; l < 13; l++) for (int q = 0; q < 13; q++) inc_[l][q] = (pts[l][0]*pts[q][0] + pts[l][1]*pts[q][1] + pts[l][2]*pts[q][2]) % 3 == 0;
    for (int i = 0; i < 13; i++) c[i] = -1;
    dfs(0);
    printf("nodes %lld configurations(PSD, rank<=12) %lld\n", nodes, sols);
    for (auto &f : found) { for (int x : f) printf("%d ", x); printf("\n"); }
}

