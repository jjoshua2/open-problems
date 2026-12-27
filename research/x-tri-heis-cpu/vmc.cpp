#include "core.hpp"
#include <chrono>

// ---------- parameter setup ----------
static vector<pair<int,int>> periods_of(const Lat &L) { return L.kind == "LxL" ? vector<pair<int,int>>{{L.size, 0}, {0, L.size}} : vector<pair<int,int>>{{L.size, L.size}, {-L.size, 2 * L.size}}; }
static double dist2(double x, double y) { double X = x + 0.5 * y, Y = sqrt(3.0) / 2 * y; return X * X + Y * Y; }

void setup_shells(WF &W, bool persite_open) {
  int N = W.N; W.shellOf.assign(N * N, -1);
  map<string, int> key;
  auto per = periods_of(W.L);
  for (int i = 0; i < N; i++) for (int j = i + 1; j < N; j++) {
    string k;
    if (W.L.bc == "P") {
      // canonical displacement under lattice translations and inversion
      int dx = W.L.co[j].first - W.L.co[i].first, dy = W.L.co[j].second - W.L.co[i].second;
      double best = 1e18; pair<int,int> bd{0, 0};
      for (int a = -2; a <= 2; a++) for (int b = -2; b <= 2; b++) for (int sg = -1; sg <= 1; sg += 2) {
        int ex = sg * (dx + a * per[0].first + b * per[1].first), ey = sg * (dy + a * per[0].second + b * per[1].second);
        double dd = dist2(ex, ey);
        if (dd < best - 1e-9 || (fabs(dd - best) < 1e-9 && make_pair(ex, ey) < bd)) { best = dd; bd = {ex, ey}; }
      }
      k = to_string(bd.first) + "," + to_string(bd.second);
    } else {
      double dd = dist2(W.L.co[j].first - W.L.co[i].first, W.L.co[j].second - W.L.co[i].second);
      k = to_string(llround(dd * 1e6));
    }
    auto it = key.find(k); int id;
    if (it == key.end()) { id = key.size(); key[k] = id; } else id = it->second;
    W.shellOf[i * N + j] = W.shellOf[j * N + i] = id;
  }
  W.nShell = key.size();
}

void setup_triangles(WF &W) {
  int N = W.N; set<array<int,3>> ts;
  for (auto &b : W.L.nn) for (int k : W.L.nbr[b.first]) if (k != b.second && find(W.L.nbr[b.second].begin(), W.L.nbr[b.second].end(), k) != W.L.nbr[b.second].end()) { array<int,3> t = {b.first, b.second, k}; sort(t.begin(), t.end()); ts.insert(t); }
  // type: orientation (up/down) by geometry: up if centroid ... use sign of orientation
  map<string,int> types;
  for (auto &t : ts) {
    W.tri.push_back(t);
    // orientation: compute from coordinates using minimum image is messy; use sublattice order instead
    int s0 = W.L.sub[t[0]], s1 = W.L.sub[t[1]], s2 = W.L.sub[t[2]];
    (void)s0; (void)s1; (void)s2;
    W.triType.push_back(0);
  }
  W.nTriType = 1; W.ctri.assign(1, 0.0);
  W.triOf.assign(N, {}); for (size_t t = 0; t < W.tri.size(); t++) for (int q = 0; q < 3; q++) W.triOf[W.tri[t][q]].push_back(t);
}

void build_V(WF &W, const vector<double> &p) { for (int i = 0; i < W.N * W.N; i++) W.V[i] = W.shellOf[i] >= 0 ? p[W.shellOf[i]] : 0.0; }

// ---------- walker ----------
struct Walker {
  Cfg c; vector<int> up, dn;
  void lists(int N) { up.clear(); dn.clear(); for (int i = 0; i < N; i++) (c.s[i] > 0 ? up : dn).push_back(i); }
};

struct Sampler {
  Engine &E; WF &W; int N; mt19937_64 rng; int C;
  vector<Walker> wk;
  // LEF storage
  Sampler(Engine &e, int C_, uint64_t seed) : E(e), W(e.W), N(e.N), rng(seed), C(C_) {}
  void start() {
    wk.resize(C);
    for (int c = 0; c < C; c++) {
      vector<int> idx(N); iota(idx.begin(), idx.end(), 0); shuffle(idx.begin(), idx.end(), rng);
      vector<int8_t> s(N, -1); for (int k = 0; k < N / 2; k++) s[idx[k]] = 1;
      E.init(wk[c].c, s); wk[c].lists(N);
    }
  }
  // log-weight of configuration for the sampled distribution (2 log|Psi|)
  // returns log|Psi| (not doubled) and computes needed quantities
  double logAbs(Walker &w, double *elr = nullptr) {
    double lr, ph; E.baseLog(w.c, lr, ph);
    if (!W.lef) return lr;
    cd eb = E.baseEL(w.c);
    double F = factor(w, eb.real());
    if (elr) *elr = eb.real();
    return lr + log(fabs(F) + 1e-300);
  }
  double factor(Walker &w, double ebase) {
    double u = ebase - W.m;
    if (W.lef == 1) return 1 + W.a1 * u + W.a2 * u * u;
    return 1.0;
  }
  double acc = 0, prop = 0;
  void sweep(int mult = 1) {
    uniform_real_distribution<double> U(0, 1);
    for (int c = 0; c < C; c++) {
      Walker &w = wk[c];
      double l0 = W.lef ? logAbs(w) : 0;
      for (int it = 0; it < mult * N / 2; it++) {
        int a = rng() % w.up.size(), b = rng() % w.dn.size();
        int i = w.up[a], j = w.dn[b];
        double dlr, dph; E.exchRatio(w.c, i, j, dlr, dph);
        double lnew;
        if (W.lef) {
          // apply, evaluate, revert if rejected
          E.exch(w.c, i, j);
          lnew = logAbs(w);
          prop++;
          if (log(U(rng)) < 2 * (lnew - l0)) { l0 = lnew; swap(w.up[a], w.dn[b]); acc++; }
          else E.exch(w.c, i, j);
        } else {
          prop++;
          if (log(U(rng)) < 2 * dlr) { E.exch(w.c, i, j); swap(w.up[a], w.dn[b]); acc++; }
        }
      }
    }
  }
};

// ---------- main ----------
struct Stats { double mean = 0, se = 0; };
Stats chain_stats(const vector<double> &chainMeans) { Stats s; int n = chainMeans.size(); for (double x : chainMeans) s.mean += x; s.mean /= n; double v = 0; for (double x : chainMeans) v += (x - s.mean) * (x - s.mean); s.se = n > 1 ? sqrt(v / (n - 1) / n) : 0; return s; }

int main(int argc, char **argv) {
  map<string, string> opt;
  for (int i = 1; i < argc; i++) { string a = argv[i]; auto p = a.find('='); if (p != string::npos) opt[a.substr(0, p)] = a.substr(p + 1); }
  auto get = [&](string k, string d) { return opt.count(k) ? opt[k] : d; };
  string kind = get("kind", "LxL"); int size = atoi(get("size", "12").c_str()); string bc = get("bc", "P");
  int C = atoi(get("chains", "64").c_str()); uint64_t seed = strtoull(get("seed", "1").c_str(), 0, 10);
  int therm = atoi(get("therm", "50").c_str()); int nsamp = atoi(get("samples", "20").c_str()); int dec = atoi(get("dec", "2").c_str());
  int srit = atoi(get("sr", "0").c_str()); double lr = atof(get("lr", "0.05").c_str()); double shift = atof(get("shift", "0.01").c_str());
  string load = get("load", ""), save = get("save", "");
  double phase = atof(get("phase", "1").c_str());
  WF W; W.L = make_lat(kind, size, bc); W.N = W.L.N; int N = W.N; W.V.assign(N * N, 0);
  setup_shells(W, false); setup_triangles(W);
  W.th.assign(N, 0); for (int i = 0; i < N; i++) W.th[i] = phase * 2 * M_PI / 3 * W.L.sub[i];
  int NP = W.nShell + W.nTriType;
  vector<double> p(NP, 0.0);
  // init: nn shell
  for (auto &b : W.L.nn) p[W.shellOf[b.first * N + b.second]] = -0.15;
  if (!load.empty()) { ifstream f(load); for (int i = 0; i < NP; i++) f >> p[i]; }
  build_V(W, p); for (int t = 0; t < W.nTriType; t++) W.ctri[t] = p[W.nShell + t];
  Engine E(W);
  Sampler S(E, C, seed); S.start();
  fprintf(stderr, "N=%d shells=%d tri=%zu params=%d chains=%d\n", N, W.nShell, W.tri.size(), NP, C);
  auto t0 = chrono::steady_clock::now();
  for (int it = 0; it <= srit; it++) {
    build_V(W, p); for (int t = 0; t < W.nTriType; t++) W.ctri[t] = p[W.nShell + t];
    for (auto &w : S.wk) { E.init(w.c, w.c.s); }
    S.sweep(it == 0 ? therm : dec * 2);
    // collect samples: per chain means of E, and O, and correlations
    vector<double> cm(C, 0);
    vector<double> Om(NP, 0), Em(1, 0); vector<double> OO(NP * NP, 0), OE(NP, 0);
    long ns = 0;
    vector<vector<double>> Os; vector<double> Es;
    for (int s = 0; s < nsamp; s++) {
      S.sweep(dec);
      for (int c = 0; c < C; c++) {
        Walker &w = S.wk[c];
        cd el = E.baseEL(w.c); double e = el.real() / N;   // per site S.S
        vector<double> O(NP, 0);
        for (int i = 0; i < N; i++) for (int j = i + 1; j < N; j++) O[W.shellOf[i * N + j]] += 0.5 * w.c.s[i] * w.c.s[j];
        for (size_t t = 0; t < W.tri.size(); t++) O[W.nShell + W.triType[t]] += w.c.s[W.tri[t][0]] * w.c.s[W.tri[t][1]] * w.c.s[W.tri[t][2]];
        cm[c] += e; if (it==0 && s==0 && c<3) { double dg=0; for (auto &b: W.L.nn) dg += 0.25*w.c.s[b.first]*w.c.s[b.second]; int cu=0,cd_=0; for(int q: w.up) cu += w.c.s[q]>0; for(int q: w.dn) cd_ += w.c.s[q]<0; double fm=0; for(int i=0;i<N;i++){double f=0; for(int j=0;j<N;j++) f+=W.V[i*N+j]*w.c.s[j]; fm=max(fm,fabs(f-w.c.f[i]));} fprintf(stderr, "chain %d e %.4f diag %.4f upok %d/%zu dnok %d/%zu fielderr %.2g\n", c, e, dg/N, cu, w.up.size(), cd_, w.dn.size(), fm); }
        for (int a = 0; a < NP; a++) { Om[a] += O[a]; OE[a] += O[a] * e; for (int b = 0; b < NP; b++) OO[a * NP + b] += O[a] * O[b]; }
        ns++;
      }
    }
    for (int c = 0; c < C; c++) cm[c] /= nsamp; if (it==0) { for (int c=0;c<C;c++) fprintf(stderr, "%.4f ", cm[c]); fprintf(stderr, "\n"); }
    Stats st = chain_stats(cm);
    double secs = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
    printf("iter %d E/site %.6f +- %.6f acc %.3f t %.1fs\n", it, st.mean, st.se, S.acc / max(1.0, S.prop), secs); fflush(stdout);
    if (!save.empty()) { ofstream f(save); for (double x : p) f << setprecision(17) << x << "\n"; }
    if (it == srit) break;
    // SR
    for (int a = 0; a < NP; a++) { Om[a] /= ns; OE[a] /= ns; }
    vector<double> Smat(NP * NP), g(NP);
    double Emean = st.mean;
    for (int a = 0; a < NP; a++) { g[a] = 2 * (OE[a] - Om[a] * Emean); for (int b = 0; b < NP; b++) Smat[a * NP + b] = OO[a * NP + b] / ns - Om[a] * Om[b]; }
    for (int a = 0; a < NP; a++) Smat[a * NP + a] += shift * Smat[a * NP + a] + 1e-8;
    // solve S dp = -g  (Gaussian elimination)
    vector<double> A = Smat, x(NP); for (int a = 0; a < NP; a++) x[a] = -g[a];
    for (int col = 0; col < NP; col++) {
      int piv = col; for (int r = col + 1; r < NP; r++) if (fabs(A[r * NP + col]) > fabs(A[piv * NP + col])) piv = r;
      for (int k = 0; k < NP; k++) swap(A[col * NP + k], A[piv * NP + k]); swap(x[col], x[piv]);
      if (fabs(A[col * NP + col]) < 1e-14) { x[col] = 0; continue; }
      for (int r = 0; r < NP; r++) if (r != col) { double fct = A[r * NP + col] / A[col * NP + col]; for (int k = col; k < NP; k++) A[r * NP + k] -= fct * A[col * NP + k]; x[r] -= fct * x[col]; }
    }
    for (int a = 0; a < NP; a++) if (fabs(A[a * NP + a]) > 1e-14) x[a] /= A[a * NP + a];
    double mx = 0; for (double v : x) mx = max(mx, fabs(v));
    double scale = mx * lr > 0.2 ? 0.2 / (mx * lr) : 1.0;
    for (int a = 0; a < NP; a++) p[a] += lr * scale * x[a];
  }
}
