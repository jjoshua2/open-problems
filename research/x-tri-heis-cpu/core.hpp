// Triangular Heisenberg VMC: 120-degree phase x spin Jastrow (pair shells + triangle terms) x local-energy factor.
// Internal units S.S ; per-site S.S energy = total / N ; Pauli total = 4 * S.S total.
#include <bits/stdc++.h>
using namespace std;
typedef complex<double> cd;

struct Lat {
  int N; string kind; int size; string bc;
  vector<pair<int,int>> co;
  vector<pair<int,int>> nn;
  vector<int> sub;
  vector<vector<int>> nbr;
};
Lat make_lat(const string &kind, int size, const string &bc) {
  Lat L; L.kind = kind; L.size = size; L.bc = bc;
  if (kind == "LxL") { for (int x = 0; x < size; x++) for (int y = 0; y < size; y++) L.co.push_back({x, y}); }
  else { int m = size; for (int u = 0; u < m; u++) for (int v = 0; v < m; v++) for (int s = 0; s < 3; s++) { int ox = s == 1 ? 1 : 0, oy = s == 2 ? 1 : 0; L.co.push_back({u - v + ox, u + 2 * v + oy}); } }
  L.N = L.co.size();
  map<pair<int,int>, int> idx; for (int i = 0; i < L.N; i++) idx[L.co[i]] = i;
  vector<pair<int,int>> per = kind == "LxL" ? vector<pair<int,int>>{{size, 0}, {0, size}} : vector<pair<int,int>>{{size, size}, {-size, 2 * size}};
  auto find = [&](int x, int y) -> int {
    if (bc == "O") { auto it = idx.find({x, y}); return it == idx.end() ? -1 : it->second; }
    int hits = 0, res = -1;
    for (int a = -2; a <= 2; a++) for (int b = -2; b <= 2; b++) { auto it = idx.find({x + a * per[0].first + b * per[1].first, y + a * per[0].second + b * per[1].second}); if (it != idx.end()) { hits++; res = it->second; } }
    if (hits != 1) { fprintf(stderr, "bad lookup\n"); exit(1); }
    return res;
  };
  set<pair<int,int>> seen;
  int D[3][2] = {{1, 0}, {0, 1}, {-1, 1}};
  for (int i = 0; i < L.N; i++) for (auto &d : D) { int j = find(L.co[i].first + d[0], L.co[i].second + d[1]); if (j < 0 || j == i) continue; auto p = minmax(i, j); if (seen.count({p.first, p.second})) continue; seen.insert({p.first, p.second}); L.nn.push_back({p.first, p.second}); }
  L.nbr.assign(L.N, {});
  for (auto &b : L.nn) { L.nbr[b.first].push_back(b.second); L.nbr[b.second].push_back(b.first); }
  for (int i = 0; i < L.N; i++) L.sub.push_back(((L.co[i].first + 2 * L.co[i].second) % 3 + 3) % 3);
  return L;
}

struct WF {
  Lat L; int N;
  vector<double> V;                 // pair couplings
  vector<array<int,3>> tri; vector<int> triType; vector<double> ctri;
  vector<vector<int>> triOf;
  vector<double> th;
  // parameter map: shells
  vector<int> shellOf;              // N*N -> shell index (-1 none)
  int nShell = 0, nTriType = 0;
  // LEF
  int lef = 0;                      // 0 none; 1 polynomial: F = 1 + a1 (E-m) + a2 (E-m)^2 ; 2 bounded form
  double a1 = 0, a2 = 0, m = 0;
  double t = 0, s = 0, w = 0, q = 1e9, k = 1e9; // bounded form
  int useW = 0;
};

struct Cfg { vector<int8_t> s; vector<double> f; };

struct Engine {
  WF &W; int N; vector<double> &V;
  Engine(WF &W_) : W(W_), N(W_.N), V(W_.V) {}
  void init(Cfg &c, const vector<int8_t> &s) {
    c.s = s; c.f.assign(N, 0);
    for (int i = 0; i < N; i++) { double a = 0; const double *Vi = &V[i * N]; for (int j = 0; j < N; j++) a += Vi[j] * s[j]; c.f[i] = a; }
  }
  void exch(Cfg &c, int i, int j) { flip(c, i); flip(c, j); }
  void flip(Cfg &c, int k) {
    double d = -2.0 * c.s[k];
    for (int m = 0; m < N; m++) c.f[m] += d * V[m * N + k];
    c.s[k] = -c.s[k];
  }
  double triVal(const vector<int8_t> &s, int flipped1 = -1, int flipped2 = -1) {
    double a = 0;
    for (size_t t = 0; t < W.tri.size(); t++) {
      auto &T = W.tri[t]; int p = s[T[0]] * s[T[1]] * s[T[2]];
      for (int q = 0; q < 3; q++) if (T[q] == flipped1 || T[q] == flipped2) p = -p;
      a += W.ctri[W.triType[t]] * p;
    }
    return a;
  }
  // log-ratio of base psi for exchanging up site i and down site j
  void exchRatio(const Cfg &c, int i, int j, double &dlr, double &dph) {
    int si = c.s[i], sj = c.s[j];
    double d = -si * c.f[i];
    for (int t : W.triOf[i]) { auto &T = W.tri[t]; d += -2.0 * W.ctri[W.triType[t]] * c.s[T[0]] * c.s[T[1]] * c.s[T[2]]; }
    dph = -W.th[i] * si;
    double fj = c.f[j] - 2.0 * si * V[j * N + i];
    d += -sj * fj;
    for (int t : W.triOf[j]) {
      auto &T = W.tri[t]; int p = c.s[T[0]] * c.s[T[1]] * c.s[T[2]];
      for (int q = 0; q < 3; q++) if (T[q] == i) p = -p;
      d += -2.0 * W.ctri[W.triType[t]] * p;
    }
    dph += -W.th[j] * sj;
    dlr = d;
  }
  cd baseEL(const Cfg &c) {
    cd E = 0;
    for (auto &b : W.L.nn) {
      int i = b.first, j = b.second;
      if (c.s[i] == c.s[j]) E += 0.25;
      else { int up = c.s[i] > 0 ? i : j, dn = c.s[i] > 0 ? j : i; double dlr, dph; exchRatio(c, up, dn, dlr, dph); E += -0.25 + 0.5 * exp(cd(dlr, dph)); }
    }
    return E;
  }
  // full log of base psi (for checks)
  void baseLog(const Cfg &c, double &lr, double &ph) {
    double a = 0; for (int i = 0; i < N; i++) a += c.s[i] * c.f[i];
    lr = 0.25 * a + triVal(c.s);
    ph = 0; for (int i = 0; i < N; i++) ph += W.th[i] * c.s[i] * 0.5;
  }
};
