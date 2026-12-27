// Open-boundary square Heisenberg: Marshall sign + spin Jastrow (+ Lanczos factors). S.S units.
// usage: see main
#include <bits/stdc++.h>
using namespace std;
typedef long long ll;

static uint64_t rs;
static inline uint64_t rnd() { rs ^= rs << 13; rs ^= rs >> 7; rs ^= rs << 17; return rs; }
static inline double urand() { return (rnd() >> 11) * (1.0 / 9007199254740992.0); }
static inline int irand(int n) { return (int)(rnd() % (uint64_t)n); }

int L, N;
vector<int> Xc, Yc, sub;          // coords, sublattice (x+y)&1
vector<pair<int,int>> bonds;
vector<vector<int>> nbr;         // neighbours per site

void geometry(int L_) {
  L = L_; N = L * L; Xc.resize(N); Yc.resize(N); sub.resize(N); nbr.assign(N, {}); bonds.clear();
  for (int x = 0; x < L; x++) for (int y = 0; y < L; y++) { int i = x * L + y; Xc[i] = x; Yc[i] = y; sub[i] = (x + y) & 1; }
  for (int x = 0; x < L; x++) for (int y = 0; y < L; y++) {
    int i = x * L + y;
    if (x + 1 < L) bonds.push_back({i, (x + 1) * L + y});
    if (y + 1 < L) bonds.push_back({i, x * L + y + 1});
  }
  for (auto &b : bonds) { nbr[b.first].push_back(b.second); nbr[b.second].push_back(b.first); }
}

// ---------- parameters ----------
// kind 0: shell (min(|dx|,|dy|), max)  -- bulk, translation invariant
// kind 1: shell + edge class: for pairs with cheb distance <= RC, class = sorted pair of site classes
// site class: (min(dxe,dye) capped at DC, max capped)
int RC = 6, DC = 3;
struct Param { int kind; int a, b, c, d, e; };
vector<Param> params;
vector<int> pidx;   // N*N -> param index (symmetric, diag unused)
vector<double> pv;

int siteclass(int i) {
  int dxe = min(Xc[i], L - 1 - Xc[i]), dye = min(Yc[i], L - 1 - Yc[i]);
  int a = min(dxe, dye), b = max(dxe, dye);
  a = min(a, DC); b = min(b, DC);
  return a * (DC + 1) + b;
}

void build_params(bool use_edge) {
  map<tuple<int,int,int,int,int,int>, int> mp;
  params.clear(); pidx.assign((size_t)N * N, -1);
  for (int i = 0; i < N; i++) for (int j = i + 1; j < N; j++) {
    int dx = abs(Xc[i] - Xc[j]), dy = abs(Yc[i] - Yc[j]);
    int a = min(dx, dy), b = max(dx, dy);
    tuple<int,int,int,int,int,int> key;
    if (use_edge && max(dx, dy) <= RC) {
      int c1 = siteclass(i), c2 = siteclass(j);
      key = {1, a, b, min(c1, c2), max(c1, c2), 0};
    } else key = {0, a, b, 0, 0, 0};
    auto it = mp.find(key);
    int k;
    if (it == mp.end()) { k = params.size(); mp[key] = k; params.push_back({get<0>(key), a, b, get<3>(key), get<4>(key), 0}); }
    else k = it->second;
    pidx[(size_t)i * N + j] = pidx[(size_t)j * N + i] = k;
  }
}

vector<double> V; // N*N table
void build_V() {
  V.assign((size_t)N * N, 0.0);
  for (int i = 0; i < N; i++) for (int j = 0; j < N; j++) if (i != j) V[(size_t)i * N + j] = pv[pidx[(size_t)i * N + j]];
}

// ---------- configuration ----------
struct Conf {
  vector<int8_t> s;
  vector<double> h;   // h_i = sum_{k != i} v_ik s_k
  void init(const vector<int8_t> &s0) {
    s = s0; h.assign(N, 0.0);
    for (int i = 0; i < N; i++) { double t = 0; const double *v = &V[(size_t)i * N]; for (int k = 0; k < N; k++) if (k != i) t += v[k] * s[k]; h[i] = t; }
  }
  void flip(int a) { // flip site a
    int sa = s[a];
    const double *v = &V[(size_t)a * N];
    for (int i = 0; i < N; i++) if (i != a) h[i] -= 2.0 * v[i] * sa;
    s[a] = -sa;
  }
  double J() const { double t = 0; for (int i = 0; i < N; i++) t += s[i] * h[i]; return 0.5 * t; } // sum_{i<j} v s s
  int marshall_odd() const { int c = 0; for (int i = 0; i < N; i++) if (sub[i] == 0 && s[i] < 0) c++; return c & 1; }
};

// delta J when flipping the set of sites F (distinct), using current h
double deltaJ(const Conf &c, const vector<int> &F) {
  double t = 0;
  for (int a : F) t += c.s[a] * c.h[a];
  double t2 = 0;
  for (size_t x = 0; x < F.size(); x++) for (size_t y = x + 1; y < F.size(); y++) t2 += V[(size_t)F[x] * N + F[y]] * c.s[F[x]] * c.s[F[y]];
  return -2.0 * t + 4.0 * t2;
}
int flip_sign_odd(const vector<int> &F) { int c = 0; for (int a : F) if (sub[a] == 0) c++; return c & 1; }

// signed ratio psi0(x with F flipped) / psi0(x)
double psiratio(const Conf &c, const vector<int> &F) {
  double r = exp(deltaJ(c, F));
  return flip_sign_odd(F) ? -r : r;
}

double diag_energy(const vector<int8_t> &s) {
  double t = 0; for (auto &b : bonds) t += s[b.first] * s[b.second]; return 0.25 * t;
}

// local energy of base state, and list of flippable bonds with signed ratios
double eloc_base(const Conf &c, vector<double> *rat = nullptr, vector<int> *which = nullptr) {
  double E = diag_energy(c.s);
  if (rat) { rat->clear(); which->clear(); }
  for (size_t b = 0; b < bonds.size(); b++) {
    int i = bonds[b].first, j = bonds[b].second;
    if (c.s[i] == c.s[j]) continue;
    vector<int> F = {i, j};
    double r = psiratio(c, F);
    E += 0.5 * r;
    if (rat) { rat->push_back(r); which->push_back((int)b); }
  }
  return E;
}

// (H^2 psi)/psi for base state
double h2_base(const Conf &c) {
  double E0 = eloc_base(c);
  double W = diag_energy(c.s) * E0;   // diagonal term H_xx * (H psi)(x) / psi(x)
  // off-diagonal: sum_b 1/2 * r_b * E_L(x^b)
  for (auto &b : bonds) {
    int i = b.first, j = b.second;
    if (c.s[i] == c.s[j]) continue;
    vector<int> F = {i, j};
    double rb = psiratio(c, F);
    // configuration z = x^b : spins
    // E_L(z) = diag(z) + sum_{b'} 1/2 psi(z^{b'})/psi(z)
    // compute via ratios relative to x
    vector<int8_t> sz = c.s; sz[i] = -sz[i]; sz[j] = -sz[j];
    double Ez = diag_energy(sz);
    for (auto &b2 : bonds) {
      int p = b2.first, q = b2.second;
      if (sz[p] == sz[q]) continue;
      // sites flipped from x to z^{b2}: symmetric difference of F and {p,q}
      vector<int> G;
      for (int a : F) if (a != p && a != q) G.push_back(a);
      for (int a : {p, q}) if (a != i && a != j) G.push_back(a);
      double rz_x; // psi(z^b2)/psi(x)
      if (G.empty()) rz_x = 1.0; else rz_x = psiratio(c, G);
      double r = rz_x / rb; // psi(z^b2)/psi(z)
      Ez += 0.5 * r;
    }
    W += 0.5 * rb * Ez;
  }
  return W;
}

// ---------- dressed state ----------
// order 0: base
// order 1: g = 1 + c1 (E - m)
// order 2: g = 1 + c1 (E - m) + c2 (Q - w), Q = (H^2 psi)/psi - E^2
int order = 0; double c1 = 0, c2 = 0, mshift = 0, wshift = 0;

double gfun(double E, double Q) {
  if (order == 0) return 1.0;
  if (order == 1) return 1.0 + c1 * (E - mshift);
  return 1.0 + c1 * (E - mshift) + c2 * (Q - wshift);
}

// local energy of dressed state and log|g|, sign of g
struct Dressed { double logabsg; int neg; double eloc; double E0; double Q; };

Dressed dressed(Conf &c) {
  Dressed d;
  if (order == 0) { d.E0 = eloc_base(c); d.Q = 0; d.logabsg = 0; d.neg = 0; d.eloc = d.E0; return d; }
  // base ratios
  double E0 = diag_energy(c.s);
  vector<int> fb; vector<double> rb;
  for (size_t b = 0; b < bonds.size(); b++) {
    int i = bonds[b].first, j = bonds[b].second;
    if (c.s[i] == c.s[j]) continue;
    double r = psiratio(c, {i, j});
    E0 += 0.5 * r; fb.push_back((int)b); rb.push_back(r);
  }
  vector<double> Ez(fb.size()), Qz(fb.size(), 0);
  double H2 = 0;
  for (size_t t = 0; t < fb.size(); t++) {
    auto &b = bonds[fb[t]];
    int i = b.first, j = b.second;
    vector<int8_t> sz = c.s; sz[i] = -sz[i]; sz[j] = -sz[j];
    double Ez_ = diag_energy(sz);
    // collect neighbours of z
    vector<int> gb; vector<double> rz; // ratio psi(z^b')/psi(z)
    for (size_t b2 = 0; b2 < bonds.size(); b2++) {
      int p = bonds[b2].first, q = bonds[b2].second;
      if (sz[p] == sz[q]) continue;
      vector<int> G;
      for (int a : {i, j}) if (a != p && a != q) G.push_back(a);
      for (int a : {p, q}) if (a != i && a != j) G.push_back(a);
      double rz_x = G.empty() ? 1.0 : psiratio(c, G);
      gb.push_back((int)b2); rz.push_back(rz_x / rb[t]);
      Ez_ += 0.5 * rz_x / rb[t];
    }
    Ez[t] = Ez_;
    if (order == 2) {
      // Q(z) = (H^2 psi)(z)/psi(z) - Ez^2 ; (H^2 psi)(z)/psi(z) = diag(z) Ez + sum 1/2 r(z,z') E_L(z')
      double H2z = diag_energy(sz) * Ez_;
      for (size_t u = 0; u < gb.size(); u++) {
        int p = bonds[gb[u]].first, q = bonds[gb[u]].second;
        vector<int8_t> sw = sz; sw[p] = -sw[p]; sw[q] = -sw[q];
        double Ew = diag_energy(sw);
        for (auto &b3 : bonds) {
          int a1 = b3.first, a2 = b3.second;
          if (sw[a1] == sw[a2]) continue;
          // ratio psi(w^b3)/psi(w): compute psi(w^b3)/psi(x) and psi(w)/psi(x)
          // w = x flipped by symdiff({i,j},{p,q}); w^b3 flips {a1,a2} more
          vector<int> G;
          auto toggle = [&](int a) { auto it = find(G.begin(), G.end(), a); if (it == G.end()) G.push_back(a); else G.erase(it); };
          toggle(i); toggle(j); toggle(p); toggle(q); toggle(a1); toggle(a2);
          double rw_x = G.empty() ? 1.0 : psiratio(c, G);
          double rzw = rb[t] * rz[u]; // psi(w)/psi(x)
          Ew += 0.5 * rw_x / rzw;
        }
        H2z += 0.5 * rz[u] * Ew;
      }
      Qz[t] = H2z - Ez_ * Ez_;
    }
    H2 += 0.5 * rb[t] * Ez_;
  }
  H2 += diag_energy(c.s) * E0;
  d.E0 = E0; d.Q = H2 - E0 * E0;
  double g = gfun(E0, d.Q);
  d.neg = g < 0; d.logabsg = log(fabs(g));
  // dressed local energy
  double Ed = diag_energy(c.s);
  for (size_t t = 0; t < fb.size(); t++) {
    double gz = gfun(Ez[t], Qz[t]);
    Ed += 0.5 * rb[t] * gz / g;
  }
  d.eloc = Ed;
  return d;
}


// log|g| and base quantities without dressed local energy
void base_logg(Conf &c, double &logabsg, double &E0, double &Q) {
  if (order == 0) { logabsg = 0; E0 = 0; Q = 0; return; }
  E0 = eloc_base(c);
  Q = 0;
  if (order == 2) { double H2 = h2_base(c); Q = H2 - E0 * E0; }
  double g = gfun(E0, Q);
  logabsg = log(fabs(g));
}

// ---------- sampling ----------
struct Sampler {
  Conf c;
  vector<int> ups, dns;
  int accepted = 0, tried = 0;
  void start(uint64_t seed) {
    rs = seed * 0x9E3779B97F4A7C15ULL + 12345; for (int k = 0; k < 20; k++) rnd();
    vector<int8_t> s(N, 1);
    vector<int> idx(N); iota(idx.begin(), idx.end(), 0);
    for (int k = N - 1; k > 0; k--) swap(idx[k], idx[irand(k + 1)]);
    for (int k = 0; k < N / 2; k++) s[idx[k]] = -1;
    c.init(s);
  }
  void set(const vector<int8_t> &s) { c.init(s); }
  double logpsi2_base() { return 2.0 * c.J(); } // probability weight log, sign irrelevant
  // one exchange proposal
  bool step_base() {
    int a, b;
    do { a = irand(N); } while (c.s[a] < 0);
    do { b = irand(N); } while (c.s[b] > 0);
    double dJ = deltaJ(c, {a, b});
    tried++;
    if (log(urand() + 1e-300) < 2.0 * dJ) { c.flip(a); c.flip(b); accepted++; return true; }
    return false;
  }
  void sweep_base() { for (int k = 0; k < N; k++) step_base(); }
};

// derivatives of log|psi| wrt params for base Jastrow: O_k = sum_{pairs in k} s_i s_j
void derivs_base(const Conf &c, vector<double> &O) {
  O.assign(params.size(), 0.0);
  for (int i = 0; i < N; i++) {
    const int *pi = &pidx[(size_t)i * N];
    for (int j = i + 1; j < N; j++) O[pi[j]] += c.s[i] * c.s[j];
  }
}

// solve small dense system
bool solve(vector<double> &A, vector<double> &b, int n) {
  for (int k = 0; k < n; k++) {
    int piv = k; for (int i = k + 1; i < n; i++) if (fabs(A[i * n + k]) > fabs(A[piv * n + k])) piv = i;
    if (fabs(A[piv * n + k]) < 1e-300) return false;
    if (piv != k) { for (int j = 0; j < n; j++) swap(A[k * n + j], A[piv * n + j]); swap(b[k], b[piv]); }
    for (int i = k + 1; i < n; i++) { double f = A[i * n + k] / A[k * n + k]; if (f == 0) continue; for (int j = k; j < n; j++) A[i * n + j] -= f * A[k * n + j]; b[i] -= f * b[k]; }
  }
  for (int k = n - 1; k >= 0; k--) { double t = b[k]; for (int j = k + 1; j < n; j++) t -= A[k * n + j] * b[j]; b[k] = t / A[k * n + k]; }
  return true;
}

void save_params(const string &fn) {
  FILE *f = fopen(fn.c_str(), "w");
  fprintf(f, "%d %d %d %d %zu\n", L, RC, DC, order, params.size());
  fprintf(f, "%.17g %.17g %.17g %.17g\n", c1, c2, mshift, wshift);
  for (size_t k = 0; k < params.size(); k++) fprintf(f, "%d %d %d %d %d %.17g\n", params[k].kind, params[k].a, params[k].b, params[k].c, params[k].d, pv[k]);
  fclose(f);
}
// load params, matching by key; shells transfer across L by (kind,a,b,c,d)
void load_params(const string &fn, bool use_edge) {
  FILE *f = fopen(fn.c_str(), "r");
  int L0, RC0, DC0, o0; size_t np; fscanf(f, "%d %d %d %d %zu", &L0, &RC0, &DC0, &o0, &np);
  double a1, a2, a3, a4; fscanf(f, "%lf %lf %lf %lf", &a1, &a2, &a3, &a4); c1 = a1; c2 = a2; mshift = a3; wshift = a4; order = o0;
  map<tuple<int,int,int,int,int>, double> mp;
  for (size_t k = 0; k < np; k++) { int kd, a, b, c, d; double v; fscanf(f, "%d %d %d %d %d %lf", &kd, &a, &b, &c, &d, &v); mp[{kd, a, b, c, d}] = v; }
  fclose(f);
  RC = RC0; DC = DC0;
  build_params(use_edge);
  pv.assign(params.size(), 0.0);
  int miss = 0;
  for (size_t k = 0; k < params.size(); k++) {
    auto key = make_tuple(params[k].kind, params[k].a, params[k].b, params[k].c, params[k].d);
    auto it = mp.find(key);
    if (it != mp.end()) pv[k] = it->second;
    else {
      // fall back to bulk shell value if an edge class is missing
      auto it2 = mp.find(make_tuple(0, params[k].a, params[k].b, 0, 0));
      if (it2 != mp.end()) pv[k] = it2->second; else miss++;
    }
  }
  fprintf(stderr, "loaded %zu params, missing %d\n", params.size(), miss);
}

double hill(vector<double> x) {
  int n = x.size();
  vector<double> y = x; nth_element(y.begin(), y.begin() + n / 2, y.end()); double med = y[n / 2];
  vector<double> d(n); for (int i = 0; i < n; i++) d[i] = fabs(x[i] - med);
  sort(d.rbegin(), d.rend());
  auto h = [&](int k) { k = min(max(k, 10), n - 1); double ref = d[k]; if (ref <= 0) return 1e9; double m = 0; for (int i = 0; i < k; i++) m += log(d[i] / ref); m /= k; return m > 0 ? 1.0 / m : 1e9; };
  double a1 = h((int)sqrt((double)n));
  double a2 = 0.001 * n >= 50 ? h((int)(0.001 * n)) : 1e9;
  return min(a1, a2);
}

// block statistics: samples stored per chain in order
void stats(const vector<double> &E, int nchains, const char *tag) {
  int M = E.size(); double mean = 0; for (double e : E) mean += e; mean /= M;
  double var = 0; for (double e : E) var += (e - mean) * (e - mean); var /= (M - 1);
  // blocking: split each chain into blocks
  int per = M / nchains;
  double best = 0; int bestb = 1;
  for (int nb = 1; nb <= per / 2; nb *= 2) {
    int blen = per / nb; vector<double> bm;
    for (int ch = 0; ch < nchains; ch++) for (int b = 0; b < nb; b++) { double t = 0; for (int k = 0; k < blen; k++) t += E[(size_t)ch * per + b * blen + k]; bm.push_back(t / blen); }
    double m2 = 0; for (double t : bm) m2 += t; m2 /= bm.size();
    double v2 = 0; for (double t : bm) v2 += (t - m2) * (t - m2); v2 /= (bm.size() - 1);
    double se = sqrt(v2 / bm.size());
    if (se > best) { best = se; bestb = blen; }
  }
  double se_iid = sqrt(var / M);
  printf("%s n %d mean_per_site %.8f se_block %.8f se_iid %.8f (block %d) hill %.3f var %.6g\n", tag, M, mean / N, best / N, se_iid / N, bestb, hill(E), var);
  fflush(stdout);
}

vector<int8_t> random_sz0() {
  vector<int8_t> s(N, 1); vector<int> idx(N); iota(idx.begin(), idx.end(), 0);
  for (int k = N - 1; k > 0; k--) swap(idx[k], idx[irand(k + 1)]);
  for (int k = 0; k < N / 2; k++) s[idx[k]] = -1;
  return s;
}

int main(int argc, char **argv) {
  string mode = argv[1];
  L = atoi(argv[2]);
  geometry(L);
  map<string, string> opt;
  for (int i = 3; i < argc; i++) { string a = argv[i]; if (a.rfind("--", 0) == 0 && i + 1 < argc) { opt[a.substr(2)] = argv[++i]; } }
  auto geti = [&](string k, int d) { return opt.count(k) ? atoi(opt[k].c_str()) : d; };
  auto getd = [&](string k, double d) { return opt.count(k) ? atof(opt[k].c_str()) : d; };
  auto gets = [&](string k, string d) { return opt.count(k) ? opt[k] : d; };
  bool use_edge = geti("edge", 1);
  RC = geti("rc", 6); DC = geti("dc", 3);

  if (mode == "sr") {
    int steps = geti("steps", 100), nsamp = geti("samples", 512), nchains = geti("chains", 16), burn = geti("burn", 200);
    double lr = getd("lr", 0.05), lam = getd("lambda", 1e-3);
    uint64_t seed = geti("seed", 1);
    string out = gets("out", "p.txt"), in = gets("in", "");
    int thin = geti("thin", 2), ckpt = geti("ckpt", 10);
    if (in != "") load_params(in, use_edge); else { build_params(use_edge); pv.assign(params.size(), 0.0);
      // init: nearest neighbour negative
      for (size_t k = 0; k < params.size(); k++) { double r = sqrt((double)params[k].a * params[k].a + (double)params[k].b * params[k].b); pv[k] = -0.1 / (r * r) * (params[k].a + params[k].b > 0); }
    }
    order = 0;
    build_V();
    fprintf(stderr, "params %zu bonds %zu\n", params.size(), bonds.size());
    // chains
    vector<Sampler> ch(nchains);
    rs = seed * 777 + 1; for (int k = 0; k < 10; k++) rnd();
    vector<uint64_t> cseed(nchains); for (int c = 0; c < nchains; c++) cseed[c] = rnd();
    for (int c = 0; c < nchains; c++) { ch[c].start(cseed[c]); for (int b = 0; b < burn; b++) ch[c].sweep_base(); }
    int P = params.size();
    for (int st = 0; st < steps; st++) {
      vector<vector<double>> Os; vector<double> Es;
      for (int c = 0; c < nchains; c++) {
        rs = cseed[c];
        int per = nsamp / nchains;
        for (int m = 0; m < per; m++) {
          for (int t = 0; t < thin; t++) ch[c].sweep_base();
          vector<double> O; derivs_base(ch[c].c, O); Os.push_back(O); Es.push_back(eloc_base(ch[c].c));
        }
        cseed[c] = rs;
      }
      int M = Os.size();
      double Em = 0; for (double e : Es) Em += e; Em /= M;
      vector<double> Om(P, 0); for (auto &O : Os) for (int k = 0; k < P; k++) Om[k] += O[k]; for (int k = 0; k < P; k++) Om[k] /= M;
      // kernel
      vector<double> K((size_t)M * M), rhs(M);
      for (int i = 0; i < M; i++) {
        rhs[i] = Es[i] - Em;
        for (int j = i; j < M; j++) { double t = 0; for (int k = 0; k < P; k++) t += (Os[i][k] - Om[k]) * (Os[j][k] - Om[k]); K[(size_t)i * M + j] = K[(size_t)j * M + i] = t; }
      }
      for (int i = 0; i < M; i++) K[(size_t)i * M + i] += lam * M * (1.0) * 1.0 * P / P + 0.0;
      // scale lambda relative? use lam * trace/M
      double tr = 0; for (int i = 0; i < M; i++) tr += K[(size_t)i * M + i];
      for (int i = 0; i < M; i++) K[(size_t)i * M + i] += lam * tr / M;
      vector<double> Kc = K, w = rhs;
      solve(Kc, w, M);
      vector<double> dp(P, 0);
      for (int i = 0; i < M; i++) for (int k = 0; k < P; k++) dp[k] += (Os[i][k] - Om[k]) * w[i];
      double mx = 0; for (int k = 0; k < P; k++) mx = max(mx, fabs(lr * dp[k]));
      double scale = mx > 0.05 ? 0.05 / mx : 1.0;
      for (int k = 0; k < P; k++) pv[k] -= lr * scale * dp[k];
      build_V();
      for (int c = 0; c < nchains; c++) ch[c].c.init(ch[c].c.s);
      double var = 0; for (double e : Es) var += (e - Em) * (e - Em); var /= M;
      int acc = 0, tr_ = 0; for (auto &c : ch) { acc += c.accepted; tr_ += c.tried; }
      printf("step %d E/site %.7f var %.5g acc %.3f maxstep %.4f\n", st, Em / N, var, (double)acc / max(1, tr_), mx);
      fflush(stdout);
      if ((st + 1) % ckpt == 0) save_params(out);
    }
    save_params(out);
    return 0;
  }

  if (mode == "eval") {
    string in = gets("in", "p.txt");
    load_params(in, use_edge);
    order = geti("order", order);
    if (opt.count("c1")) c1 = getd("c1", 0);
    if (opt.count("c2")) c2 = getd("c2", 0);
    if (opt.count("m")) mshift = getd("m", 0);
    if (opt.count("w")) wshift = getd("w", 0);
    build_V();
    int nsamp = geti("samples", 4096), nchains = geti("chains", 16), burn = geti("burn", 300), thin = geti("thin", 2);
    uint64_t seed = geti("seed", 1);
    string dump = gets("dump", "");
    vector<double> E; vector<int8_t> saved;
    int acc = 0, tr_ = 0;
    rs = seed * 31337 + 5; for (int k = 0; k < 10; k++) rnd();
    vector<uint64_t> cseed(nchains); for (int c = 0; c < nchains; c++) cseed[c] = rnd();
    int per = nsamp / nchains;
    for (int c = 0; c < nchains; c++) {
      Sampler sm; sm.start(cseed[c]);
      // burn with dressed acceptance if order>0
      auto logp = [&](Sampler &s) { if (order == 0) return 2.0 * s.c.J(); double lg, e0, q; base_logg(s.c, lg, e0, q); return 2.0 * (s.c.J() + lg); };
      for (int b = 0; b < burn * N; b++) {
        int a, bb; do { a = irand(N); } while (sm.c.s[a] < 0); do { bb = irand(N); } while (sm.c.s[bb] > 0);
        double lp0 = logp(sm); sm.c.flip(a); sm.c.flip(bb); double lp1 = logp(sm);
        if (log(urand() + 1e-300) < lp1 - lp0) {} else { sm.c.flip(a); sm.c.flip(bb); }
      }
      for (int m = 0; m < per; m++) {
        for (int t = 0; t < thin * N; t++) {
          int a, bb; do { a = irand(N); } while (sm.c.s[a] < 0); do { bb = irand(N); } while (sm.c.s[bb] > 0);
          double lp0 = logp(sm); sm.c.flip(a); sm.c.flip(bb); double lp1 = logp(sm);
          tr_++;
          if (log(urand() + 1e-300) < lp1 - lp0) acc++; else { sm.c.flip(a); sm.c.flip(bb); }
        }
        Dressed d = dressed(sm.c);
        E.push_back(d.eloc);
        if (dump != "") for (int i = 0; i < N; i++) saved.push_back(sm.c.s[i]);
      }
    }
    char tag[64]; snprintf(tag, 64, "eval order %d c1 %.5g c2 %.5g", order, c1, c2);
    stats(E, nchains, tag);
    printf("acc %.4f\n", (double)acc / max(1, tr_));
    if (dump != "") { FILE *f = fopen(dump.c_str(), "wb"); fwrite(saved.data(), 1, saved.size(), f); fclose(f);
      FILE *g = fopen((dump + ".E").c_str(), "w"); for (double e : E) fprintf(g, "%.12g\n", e); fclose(g); }
    return 0;
  }

  if (mode == "base_quant") {
    // sample base state, dump E0, Q, and maybe configs, for Lanczos coefficient scans by reweighting
    string in = gets("in", "p.txt");
    load_params(in, use_edge); order = 0; build_V();
    int nsamp = geti("samples", 4096), nchains = geti("chains", 16), burn = geti("burn", 300), thin = geti("thin", 2);
    int wantq = geti("q", 1);
    uint64_t seed = geti("seed", 1);
    string dump = gets("dump", "bq.txt");
    rs = seed * 31337 + 5; for (int k = 0; k < 10; k++) rnd();
    FILE *f = fopen(dump.c_str(), "w");
    int per = nsamp / nchains;
    for (int c = 0; c < nchains; c++) {
      Sampler sm; sm.start(rnd());
      for (int b = 0; b < burn; b++) sm.sweep_base();
      for (int m = 0; m < per; m++) {
        for (int t = 0; t < thin; t++) sm.sweep_base();
        double E0 = eloc_base(sm.c);
        double Q = wantq ? h2_base(sm.c) - E0 * E0 : 0;
        fprintf(f, "%.12g %.12g %.12g\n", sm.c.J(), E0, Q);
        if (opt.count("cfg")) { static FILE *fc = nullptr; if (!fc) fc = fopen(opt["cfg"].c_str(), "wb"); fwrite(sm.c.s.data(), 1, N, fc); fflush(fc); }
      }
    }
    fclose(f);
    return 0;
  }

  if (mode == "dump") {
    // print local energies of given configs (int8 file) for checking
    string in = gets("in", "p.txt"); load_params(in, use_edge); build_V();
    order = geti("order", order);
    if (opt.count("c1")) c1 = getd("c1", 0);
    if (opt.count("c2")) c2 = getd("c2", 0);
    if (opt.count("m")) mshift = getd("m", 0);
    if (opt.count("w")) wshift = getd("w", 0);
    string cf = gets("configs", "");
    FILE *f = fopen(cf.c_str(), "rb"); vector<int8_t> buf; int ch_; while ((ch_ = fgetc(f)) != EOF) buf.push_back((int8_t)ch_); fclose(f);
    int nc = buf.size() / N;
    for (int k = 0; k < nc; k++) {
      Conf c; vector<int8_t> s(buf.begin() + (size_t)k * N, buf.begin() + (size_t)(k + 1) * N); c.init(s);
      Dressed d = dressed(c);
      double lj = c.J(); int odd = c.marshall_odd();
      printf("%d logpsi %.15g %.15g eloc %.15g E0 %.15g Q %.15g\n", k, lj + d.logabsg, (odd ^ d.neg) ? M_PI : 0.0, d.eloc, d.E0, d.Q);
    }
    return 0;
  }

  if (mode == "scan") {
    // dressed local energies on stored configs for a grid of Lanczos coefficients, reweighted from the base distribution
    string in = gets("in", "p.txt"); load_params(in, use_edge); build_V();
    int ord = geti("order", 1);
    string cf = gets("configs", "");
    FILE *f = fopen(cf.c_str(), "rb"); vector<int8_t> buf; int ch_; while ((ch_ = fgetc(f)) != EOF) buf.push_back((int8_t)ch_); fclose(f);
    int nc = buf.size() / N;
    vector<double> c1s, c2s;
    { string g = gets("c1s", "0"); size_t p0 = 0; while (true) { size_t p1 = g.find(',', p0); c1s.push_back(atof(g.substr(p0, p1 == string::npos ? string::npos : p1 - p0).c_str())); if (p1 == string::npos) break; p0 = p1 + 1; } }
    { string g = gets("c2s", "0"); size_t p0 = 0; while (true) { size_t p1 = g.find(',', p0); c2s.push_back(atof(g.substr(p0, p1 == string::npos ? string::npos : p1 - p0).c_str())); if (p1 == string::npos) break; p0 = p1 + 1; } }
    double m = getd("m", 0), w = getd("w", 0);
    struct Acc { double sw = 0, swe = 0, sw2 = 0; };
    vector<vector<Acc>> acc(c1s.size(), vector<Acc>(c2s.size()));
    double baseE = 0;
    for (int k = 0; k < nc; k++) {
      Conf c; vector<int8_t> s(buf.begin() + (size_t)k * N, buf.begin() + (size_t)(k + 1) * N); c.init(s);
      double diag = diag_energy(c.s);
      double E0 = diag;
      vector<int> fb; vector<double> rb;
      for (size_t b = 0; b < bonds.size(); b++) {
        int i = bonds[b].first, j = bonds[b].second;
        if (c.s[i] == c.s[j]) continue;
        double r = psiratio(c, {i, j});
        E0 += 0.5 * r; fb.push_back((int)b); rb.push_back(r);
      }
      vector<double> Ez(fb.size()), Qz(fb.size(), 0);
      double H2 = diag * E0;
      for (size_t t = 0; t < fb.size(); t++) {
        auto &b = bonds[fb[t]];
        int i = b.first, j = b.second;
        vector<int8_t> sz = c.s; sz[i] = -sz[i]; sz[j] = -sz[j];
        double Ez_ = diag_energy(sz);
        vector<int> gb; vector<double> rz;
        for (size_t b2 = 0; b2 < bonds.size(); b2++) {
          int p = bonds[b2].first, q = bonds[b2].second;
          if (sz[p] == sz[q]) continue;
          vector<int> G;
          for (int a : {i, j}) if (a != p && a != q) G.push_back(a);
          for (int a : {p, q}) if (a != i && a != j) G.push_back(a);
          double rz_x = G.empty() ? 1.0 : psiratio(c, G);
          gb.push_back((int)b2); rz.push_back(rz_x / rb[t]);
          Ez_ += 0.5 * rz_x / rb[t];
        }
        Ez[t] = Ez_;
        if (ord == 2) {
          double H2z = diag_energy(sz) * Ez_;
          for (size_t u = 0; u < gb.size(); u++) {
            int p = bonds[gb[u]].first, q = bonds[gb[u]].second;
            vector<int8_t> sw = sz; sw[p] = -sw[p]; sw[q] = -sw[q];
            double Ew = diag_energy(sw);
            for (auto &b3 : bonds) {
              int a1 = b3.first, a2 = b3.second;
              if (sw[a1] == sw[a2]) continue;
              vector<int> G;
              auto toggle = [&](int a) { auto it = find(G.begin(), G.end(), a); if (it == G.end()) G.push_back(a); else G.erase(it); };
              toggle(i); toggle(j); toggle(p); toggle(q); toggle(a1); toggle(a2);
              double rw_x = G.empty() ? 1.0 : psiratio(c, G);
              double rzw = rb[t] * rz[u];
              Ew += 0.5 * rw_x / rzw;
            }
            H2z += 0.5 * rz[u] * Ew;
          }
          Qz[t] = H2z - Ez_ * Ez_;
        }
        H2 += 0.5 * rb[t] * Ez_;
      }
      double Q = H2 - E0 * E0;
      baseE += E0;
      for (size_t a = 0; a < c1s.size(); a++) for (size_t b = 0; b < c2s.size(); b++) {
        double g, gz;
        auto gf = [&](double E, double QQ) { return ord == 1 ? 1.0 + c1s[a] * (E - m) : 1.0 + c1s[a] * (E - m) + c2s[b] * (QQ - w); };
        g = gf(E0, Q);
        double Ed = diag;
        for (size_t t = 0; t < fb.size(); t++) { gz = gf(Ez[t], Qz[t]); Ed += 0.5 * rb[t] * gz / g; }
        double wt = g * g;
        acc[a][b].sw += wt; acc[a][b].swe += wt * Ed; acc[a][b].sw2 += wt * wt;
      }
    }
    printf("base mean per site %.8f configs %d\n", baseE / nc / N, nc);
    for (size_t a = 0; a < c1s.size(); a++) for (size_t b = 0; b < c2s.size(); b++) {
      double ess = acc[a][b].sw * acc[a][b].sw / acc[a][b].sw2;
      printf("c1 %.6g c2 %.6g E/site %.8f ess %.1f\n", c1s[a], c2s[b], acc[a][b].swe / acc[a][b].sw / N, ess);
    }
    return 0;
  }

  fprintf(stderr, "unknown mode\n");
  return 1;
}
