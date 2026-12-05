// Independent check: rows (v1,v2), v_s: Z/L -> {0..K-1}.
// (b) per side, value r, residue c mod M: #{u = c mod M : v(u)=r} <= B
// (c) for rows i,j (incl i=j), d != 0: sum_s #{u : v_i(s,u) = v_j(s,u+d)} = T
// disjoint: v_i(s,u) != v_j(s,u) all s,u.
// Method: side classes under S_K x Z_L (canonical = min over shifts of
// first-appearance relabelling), row orbits under (S_K x Z_L)^2 = pairs of
// side classes, full orbits add units and side swap.  For each full-orbit
// representative x: neighbours via per-side key join, then max clique.
// usage: nc L K M B T mode [args]
//   mode count            : counts rows, side classes, orbits; writes reps file
//   mode search repsfile outdir chunk nthreads : chunked search
//   mode xcheck repsfile idx : completeness self-check of neighbour join for rep idx
#include <bits/stdc++.h>
#include <omp.h>
using namespace std;
typedef unsigned long long u64;
int L, K, M, B, T;
int NU; vector<int> units;
long long KL;

static inline void decode(long long c, int *w) { for (int u = L - 1; u >= 0; u--) { w[u] = c % K; c /= K; } }
static inline long long encode(const int *w) { long long c = 0; for (int u = 0; u < L; u++) c = c * K + w[u]; return c; }

bool condB(const int *w) {
  int cnt[9][6] = {};
  for (int u = 0; u < L; u++) if (++cnt[u % M][w[u]] > B) return false;
  return true;
}
// A(d) = #{u: w(u)=w(u+d)}, d=1..L-1
void autoc(const int *w, int *A) { for (int d = 1; d < L; d++) { int s = 0; for (int u = 0; u < L; u++) s += (w[u] == w[(u + d) % L]); A[d] = s; } }
// C(d) = #{u: x(u)=w(u+d)}
void crossc(const int *x, const int *w, int *C) { for (int d = 1; d < L; d++) { int s = 0; for (int u = 0; u < L; u++) s += (x[u] == w[(u + d) % L]); C[d] = s; } }

long long canon(const int *w) {
  long long best = LLONG_MAX;
  for (int b = 0; b < L; b++) {
    int map[6]; for (int r = 0; r < K; r++) map[r] = -1; int nx = 0; long long c = 0;
    for (int u = 0; u < L; u++) { int v = w[(u + b) % L]; if (map[v] < 0) map[v] = nx++; c = c * K + map[v]; }
    best = min(best, c);
  }
  return best;
}
long long canonUnit(long long code, int a) { int w[9], w2[9]; decode(code, w); for (int u = 0; u < L; u++) w2[u] = w[(a * u) % L]; return canon(w2); }

u64 akey(const int *A) { u64 k = 0; for (int d = 1; d < L; d++) k = k * 16 + A[d]; return k; }

int main(int argc, char **argv) {
  L = atoi(argv[1]); K = atoi(argv[2]); M = atoi(argv[3]); B = atoi(argv[4]); T = atoi(argv[5]);
  string mode = argv[6];
  for (int a = 1; a < L; a++) if (__gcd(a, L) == 1) units.push_back(a);
  if (L == 1) units.push_back(0);
  KL = 1; for (int i = 0; i < L; i++) KL *= K;
  // admissible side functions: (b) and A(d) <= T
  vector<long long> SF; vector<u64> SFk;
  { int w[9], A[9];
    for (long long c = 0; c < KL; c++) { decode(c, w); if (!condB(w)) continue; autoc(w, A); bool ok = true; for (int d = 1; d < L; d++) if (A[d] > T) ok = false; if (!ok) continue; SF.push_back(c); SFk.push_back(akey(A)); } }
  fprintf(stderr, "side functions with (b), A<=T: %zu\n", SF.size());
  if (mode == "count") {
    string repsfile = argv[7];
    // count rows
    unordered_map<u64, long long> cntA;
    for (auto k : SFk) cntA[k]++;
    auto comp = [&](u64 k) { // T - each component
      u64 r = 0; int vals[9]; for (int d = L - 1; d >= 1; d--) { vals[d] = k & 15; k >>= 4; }
      for (int d = 1; d < L; d++) { if (vals[d] > T) return (u64)-1; r = r * 16 + (T - vals[d]); } return r; };
    long long rows = 0; for (auto &p : cntA) { u64 c = comp(p.first); auto it = cntA.find(c); if (it != cntA.end()) rows += p.second * it->second; }
    printf("admissible rows: %lld\n", rows);
    // side classes
    unordered_map<long long, long long> clsz; unordered_map<long long, u64> clkey;
    { int w[9]; for (size_t i = 0; i < SF.size(); i++) { decode(SF[i], w); long long c = canon(w); clsz[c]++; clkey[c] = SFk[i]; } }
    printf("side classes: %zu\n", clsz.size());
    // subgroup orbits = pairs of classes with complementary keys
    unordered_map<u64, vector<long long>> byKey; for (auto &p : clkey) byKey[p.second].push_back(p.first);
    long long subOrb = 0, fullOrb = 0, rowsCheck = 0; vector<pair<long long, long long>> reps;
    for (auto &p : byKey) { u64 c = comp(p.first); auto it = byKey.find(c); if (it == byKey.end()) continue;
      for (long long c1 : p.second) for (long long c2 : it->second) {
        subOrb++; rowsCheck += clsz[c1] * clsz[c2];
        pair<long long, long long> me(c1, c2), best = me;
        for (int a : units) { long long a1 = canonUnit(c1, a), a2 = canonUnit(c2, a); best = min(best, make_pair(a1, a2)); best = min(best, make_pair(a2, a1)); }
        if (best == me) { fullOrb++; reps.push_back(me); }
      } }
    sort(reps.begin(), reps.end());
    printf("rows (from class sizes): %lld\nsubgroup orbits: %lld\nfull orbits: %lld\n", rowsCheck, subOrb, fullOrb);
    FILE *f = fopen(repsfile.c_str(), "w"); for (auto &r : reps) fprintf(f, "%lld %lld\n", r.first, r.second); fclose(f);
    return 0;
  }
  // load reps
  vector<pair<long long, long long>> reps; { FILE *f = fopen(argv[7], "r"); long long a, b; while (fscanf(f, "%lld %lld", &a, &b) == 2) reps.push_back({a, b}); fclose(f); }
  // per side function: digits
  size_t NS = SF.size();
  vector<array<int8_t, 9>> SD(NS); for (size_t i = 0; i < NS; i++) { int w[9]; decode(SF[i], w); for (int u = 0; u < L; u++) SD[i][u] = w[u]; }

  struct Row { u64 oh[2]; uint16_t P[2][6]; int i1, i2; };
  auto makeRow = [&](int i1, int i2) { Row r; r.i1 = i1; r.i2 = i2; for (int s = 0; s < 2; s++) { r.oh[s] = 0; for (int v = 0; v < K; v++) r.P[s][v] = 0; const auto &w = SD[s ? i2 : i1]; for (int u = 0; u < L; u++) { r.oh[s] |= 1ULL << (u * K + w[u]); r.P[s][w[u]] |= 1 << u; } } return r; };
  uint16_t full = (1 << L) - 1;
  auto rot = [&](uint16_t m, int d) -> uint16_t { // bit u of result = bit (u+d) of m
    return (uint16_t)(((m >> d) | (m << (L - d))) & full); };
  auto compat = [&](const Row &y, const Row &z) -> bool {
    if ((y.oh[0] & z.oh[0]) || (y.oh[1] & z.oh[1])) return false;
    for (int d = 1; d < L; d++) { int s = 0; for (int q = 0; q < 2; q++) for (int v = 0; v < K; v++) s += __builtin_popcount(y.P[q][v] & rot(z.P[q][v], d)); if (s != T) return false; }
    return true; };

  // neighbour list for rep x via per-side key join
  auto neighbours = [&](const pair<long long, long long> &x, vector<pair<int, int>> &out) {
    int xs[2][9]; decode(x.first, xs[0]); decode(x.second, xs[1]);
    vector<pair<u64, int>> side[2];
    for (int s = 0; s < 2; s++) {
      for (size_t i = 0; i < NS; i++) { const auto &w = SD[i]; bool dis = true; for (int u = 0; u < L; u++) if (w[u] == xs[s][u]) { dis = false; break; } if (!dis) continue;
        int ww[9]; for (int u = 0; u < L; u++) ww[u] = w[u]; int C[9]; crossc(xs[s], ww, C); bool ok = true; u64 k = SFk[i]; for (int d = 1; d < L; d++) { if (C[d] > T) { ok = false; break; } k = k * 16 + C[d]; } if (!ok) continue;
        if (s == 0) { // store complement key
          u64 c = 0; u64 kk = k; int vals[18]; int n = 2 * (L - 1); for (int j = n - 1; j >= 0; j--) { vals[j] = kk & 15; kk >>= 4; } for (int j = 0; j < n; j++) c = c * 16 + (T - vals[j]); k = c; }
        side[s].push_back({k, (int)i}); }
      sort(side[s].begin(), side[s].end()); }
    // merge join
    size_t a = 0, b = 0; auto &S0 = side[0], &S1 = side[1];
    while (a < S0.size() && b < S1.size()) { if (S0[a].first < S1[b].first) a++; else if (S0[a].first > S1[b].first) b++; else {
        size_t a2 = a, b2 = b; while (a2 < S0.size() && S0[a2].first == S0[a].first) a2++; while (b2 < S1.size() && S1[b2].first == S1[b].first) b2++;
        for (size_t i = a; i < a2; i++) for (size_t j = b; j < b2; j++) out.push_back({S0[i].second, S1[j].second}); a = a2; b = b2; } }
  };

  if (mode == "xcheck") {
    int idx = atoi(argv[8]); auto x = reps[idx]; vector<pair<int, int>> nb; neighbours(x, nb);
    printf("rep %d neighbours %zu\n", idx, nb.size());
    // completeness: for sampled side-1 functions (all appearing + random), scan all side-2 functions with naive full row check
    Row X; { int xs1[9], xs2[9]; decode(x.first, xs1); decode(x.second, xs2); long long i1 = -1, i2 = -1; for (size_t i = 0; i < NS; i++) { if (SF[i] == x.first) i1 = i; if (SF[i] == x.second) i2 = i; } X = makeRow(i1, i2); }
    set<pair<int, int>> nbs(nb.begin(), nb.end()); set<int> firsts; for (auto &p : nb) firsts.insert(p.first);
    vector<int> test(firsts.begin(), firsts.end()); if (test.size() > 30) test.resize(30); mt19937 rng(idx + 7); for (int t = 0; t < 30; t++) test.push_back(rng() % NS);
    long long found = 0, missing = 0, extra = 0;
    // naive check of a row: (b) per side already, self (c), cross with x, disjoint
    auto naive = [&](int i1, int i2) { const auto &a = SD[i1], &b = SD[i2]; int xs[2][9]; decode(x.first, xs[0]); decode(x.second, xs[1]);
      for (int u = 0; u < L; u++) if (a[u] == xs[0][u] || b[u] == xs[1][u]) return false;
      for (int d = 1; d < L; d++) { int s = 0, c = 0; for (int u = 0; u < L; u++) { s += (a[u] == a[(u + d) % L]) + (b[u] == b[(u + d) % L]); c += (xs[0][u] == a[(u + d) % L]) + (xs[1][u] == b[(u + d) % L]); } if (s != T || c != T) return false; }
      return true; };
    for (int i1 : test) for (size_t i2 = 0; i2 < NS; i2++) { bool n = naive(i1, i2), in = nbs.count({i1, (int)i2}); if (n && in) found++; else if (n) missing++; else if (in) extra++; }
    printf("xcheck tested %zu side1 fns: found %lld missing %lld extra %lld\n", test.size(), found, missing, extra);
    // compat function vs naive on random pairs from nb
    long long agree = 0, dis = 0, pos = 0; for (int t = 0; t < 200000 && nb.size() > 1; t++) { auto &p = nb[rng() % nb.size()], &q = nb[rng() % nb.size()]; Row y = makeRow(p.first, p.second), z = makeRow(q.first, q.second);
      bool c1 = compat(y, z); const auto &a1 = SD[p.first], &a2 = SD[p.second], &b1 = SD[q.first], &b2 = SD[q.second]; bool c2 = true;
      for (int u = 0; u < L; u++) if (a1[u] == b1[u] || a2[u] == b2[u]) c2 = false;
      for (int d = 1; d < L && c2; d++) { int s = 0; for (int u = 0; u < L; u++) s += (a1[u] == b1[(u + d) % L]) + (a2[u] == b2[(u + d) % L]); if (s != T) c2 = false; }
      if (c1 == c2) agree++; else dis++; pos += c2; }
    printf("compat agree %lld disagree %lld (positives %lld)\n", agree, dis, pos);
    return 0;
  }
  if (mode == "search") {
    string outdir = argv[8]; int chunk = atoi(argv[9]); int nth = atoi(argv[10]);
    int lo = argc > 11 ? atoi(argv[11]) : 0, hi = argc > 12 ? atoi(argv[12]) : (int)reps.size();
    omp_set_num_threads(nth);
    int nch = (hi - lo + chunk - 1) / chunk;
    #pragma omp parallel for schedule(dynamic, 1)
    for (int ch = 0; ch < nch; ch++) {
      char fn[512]; sprintf(fn, "%s/c_%06d.txt", outdir.c_str(), lo + ch * chunk);
      { FILE *t = fopen(fn, "r"); if (t) { fclose(t); continue; } }
      string res; auto t0 = chrono::steady_clock::now();
      for (int r = lo + ch * chunk; r < min(hi, lo + (ch + 1) * chunk); r++) {
        vector<pair<int, int>> nb; neighbours(reps[r], nb);
        vector<Row> R; R.reserve(nb.size()); for (auto &p : nb) R.push_back(makeRow(p.first, p.second));
        int n = R.size(); int best = 1; long long cnt[8] = {0}; cnt[1] = 1; string ex;
        // DFS max clique containing x; count cliques of each size
        vector<int> cur;
        function<void(vector<int> &)> dfs = [&](vector<int> &cand) {
          for (size_t a = 0; a < cand.size(); a++) { int i = cand[a]; cur.push_back(i); int sz = cur.size() + 1; cnt[min(sz, 7)]++;
            if (sz > best) { best = sz; ex.clear(); for (int j : cur) { ex += to_string(SF[R[j].i1]) + "," + to_string(SF[R[j].i2]) + ";"; } }
            vector<int> nc; for (size_t b = a + 1; b < cand.size(); b++) if (compat(R[i], R[cand[b]])) nc.push_back(cand[b]);
            if (!nc.empty()) dfs(nc); cur.pop_back(); } };
        vector<int> all(n); iota(all.begin(), all.end(), 0); dfs(all);
        char buf[512]; sprintf(buf, "%d %lld %lld nb=%d max=%d k2=%lld k3=%lld k4=%lld k5=%lld k6=%lld", r, reps[r].first, reps[r].second, n, best, cnt[2], cnt[3], cnt[4], cnt[5], cnt[6]);
        res += buf; res += " ex=" + ex + "\n";
      }
      double sec = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
      string tmp = string(fn) + ".tmp"; FILE *f = fopen(tmp.c_str(), "w"); fputs(res.c_str(), f); fprintf(f, "# chunk done %.1fs\n", sec); fclose(f); rename(tmp.c_str(), fn);
    }
    return 0;
  }
}
