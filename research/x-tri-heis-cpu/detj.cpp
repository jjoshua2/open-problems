// Projected determinant (real f) x spin Jastrow, triangular Heisenberg. S.S units.
#include "vmc_lib.cpp"
#include <chrono>

static bool lu_logdet(vector<double> A, int n, double &lg, int &sg) {
  sg = 1; lg = 0;
  for (int c = 0; c < n; c++) {
    int p = c; for (int r = c + 1; r < n; r++) if (fabs(A[r * n + c]) > fabs(A[p * n + c])) p = r;
    if (p != c) { sg = -sg; for (int k = 0; k < n; k++) swap(A[p * n + k], A[c * n + k]); }
    double d = A[c * n + c];
    if (d == 0) { lg = -1e300; return false; }
    lg += log(fabs(d)); if (d < 0) sg = -sg;
    for (int r = c + 1; r < n; r++) { double g = A[r * n + c] / d; for (int k = c; k < n; k++) A[r * n + k] -= g * A[c * n + k]; }
  }
  return true;
}

struct Det {
  int N, n; const double *f; const double *V; // V pair jastrow N*N, coefficient as in log = 1/2 sum_{i<j} V_ij s_i s_j ? use sum_{i<j} v
  void logpsi(const int8_t *s, double &lg, int &sg) const {
    vector<int> up, dn; up.reserve(n); dn.reserve(n);
    for (int i = 0; i < N; i++) (s[i] > 0 ? up : dn).push_back(i);
    vector<double> A(n * n);
    for (int a = 0; a < n; a++) for (int b = 0; b < n; b++) A[a * n + b] = f[up[a] * N + dn[b]];
    lu_logdet(A, n, lg, sg);
    int sumup = 0; for (int a = 0; a < n; a++) sumup += up[a]; if (sumup & 1) sg = -sg;
    double j = 0; for (int i = 0; i < N; i++) for (int k = i + 1; k < N; k++) j += V[i * N + k] * s[i] * s[k];
    lg += j;
  }
};

int main(int argc, char **argv) {
  map<string, string> opt;
  for (int i = 1; i < argc; i++) { string a = argv[i]; auto p = a.find('='); if (p != string::npos) opt[a.substr(0, p)] = a.substr(p + 1); }
  auto get = [&](string k, string d) { return opt.count(k) ? opt[k] : d; };
  string name = get("name", "triangular_36_P");
  string ffile = get("f", "f.bin");
  int C = atoi(get("chains", "16").c_str()); uint64_t seed = strtoull(get("seed", "1").c_str(), 0, 10);
  int therm = atoi(get("therm", "20").c_str()); int nsamp = atoi(get("samples", "20").c_str()); int dec = atoi(get("dec", "1").c_str());
  int srit = atoi(get("sr", "0").c_str()); double lr = atof(get("lr", "0.05").c_str());
  string load = get("load", ""), save = get("save", "");
  // lattice from kind
  string kind = get("kind", "LxL"); int size = atoi(get("size", "6").c_str()); string bc = get("bc", "P");
  Lat L = make_lat(kind, size, bc); int N = L.N;
  WF W; W.L = L; W.N = N; setup_shells(W, false);
  int K = W.nShell; vector<double> v(K, 0);
  if (!load.empty()) { ifstream in(load); for (int i = 0; i < K; i++) in >> v[i]; }
  vector<double> V(N * N, 0);
  auto buildV = [&]() { for (int i = 0; i < N; i++) for (int j = 0; j < N; j++) V[i * N + j] = (i == j) ? 0 : v[W.shellOf[i * N + j]]; };
  buildV();
  vector<double> f(N * N);
  { FILE *h = fopen(ffile.c_str(), "rb"); if (!h) { fprintf(stderr, "no f\n"); return 1; } if (fread(f.data(), 8, N * N, h) != (size_t)N * N) { fprintf(stderr, "bad f\n"); return 1; } fclose(h); }
  Det D{N, N / 2, f.data(), V.data()};
  mt19937_64 rng(seed); uniform_real_distribution<double> U(0, 1);
  vector<vector<int8_t>> xs(C); vector<double> lp(C); vector<int> sg(C);
  vector<vector<int>> ups(C), dns(C);
  for (int c = 0; c < C; c++) {
    vector<int> idx(N); iota(idx.begin(), idx.end(), 0); shuffle(idx.begin(), idx.end(), rng);
    xs[c].assign(N, -1); for (int k = 0; k < N / 2; k++) xs[c][idx[k]] = 1;
    D.logpsi(xs[c].data(), lp[c], sg[c]);
    for (int i = 0; i < N; i++) (xs[c][i] > 0 ? ups[c] : dns[c]).push_back(i);
  }
  double acc=0, prop=0;
  auto sweep = [&](int mult) {
    for (int c = 0; c < C; c++) for (int it = 0; it < mult * N; it++) {
      int a = rng() % ups[c].size(), b = rng() % dns[c].size();
      int i = ups[c][a], j = dns[c][b];
      swap(xs[c][i], xs[c][j]);
      double lp2; int sg2; D.logpsi(xs[c].data(), lp2, sg2); prop++;
      if (log(U(rng)) < 2 * (lp2 - lp[c])) { acc++; { lp[c] = lp2; sg[c] = sg2; swap(ups[c][a], dns[c][b]); } }
      else swap(xs[c][i], xs[c][j]);
    }
  };
  auto eloc = [&](const vector<int8_t> &s, double lp0, int sg0) {
    double E = 0;
    for (auto &b : L.nn) {
      int i = b.first, j = b.second;
      if (s[i] == s[j]) E += 0.25;
      else {
        vector<int8_t> y = s; swap(y[i], y[j]);
        double lp2; int sg2; D.logpsi(y.data(), lp2, sg2);
        E += -0.25 + 0.5 * (double(sg2) / sg0) * exp(lp2 - lp0);
      }
    }
    return E;
  };
  fprintf(stderr, "N=%d shells=%d\n", N, K);
  auto t0 = chrono::steady_clock::now();
  for (int it = 0; it <= srit; it++) {
    buildV();
    for (int c = 0; c < C; c++) D.logpsi(xs[c].data(), lp[c], sg[c]);
    sweep(it == 0 ? therm : 2 * dec);
    vector<double> cm(C, 0), Om(K, 0), OE(K, 0), OO(K * K, 0); long ns = 0;
    for (int s = 0; s < nsamp; s++) {
      sweep(dec);
      for (int c = 0; c < C; c++) {
        double e = eloc(xs[c], lp[c], sg[c]) / N; if (s==0 && c==0 && it==0) { fprintf(stderr,"cfg"); for (int q=0;q<N;q++) fprintf(stderr," %d", (int)xs[c][q]); fprintf(stderr," lp %.6f sg %d e %.6f\n", lp[c], sg[c], e); }
        vector<double> O(K, 0);
        for (int i = 0; i < N; i++) for (int j = i + 1; j < N; j++) O[W.shellOf[i * N + j]] += xs[c][i] * xs[c][j];
        cm[c] += e;
        for (int a = 0; a < K; a++) { Om[a] += O[a]; OE[a] += O[a] * e; for (int b = 0; b < K; b++) OO[a * K + b] += O[a] * O[b]; }
        ns++;
      }
    }
    for (int c = 0; c < C; c++) cm[c] /= nsamp;
    double mean = 0; for (double x : cm) mean += x; mean /= C;
    double var = 0; for (double x : cm) var += (x - mean) * (x - mean); double se = C > 1 ? sqrt(var / (C - 1) / C) : 0;
    printf("acc %.3f iter %d E/site %.6f +- %.6f t %.1fs\n", acc/max(1.0,prop), it, mean, se, chrono::duration<double>(chrono::steady_clock::now() - t0).count()); fflush(stdout);
    if (!save.empty()) { ofstream o(save); for (double x : v) o << setprecision(17) << x << "\n"; }
    if (it == srit) break;
    for (int a = 0; a < K; a++) { Om[a] /= ns; OE[a] /= ns; }
    vector<double> S(K * K), g(K), x(K);
    for (int a = 0; a < K; a++) { g[a] = 2 * (OE[a] - Om[a] * mean); for (int b = 0; b < K; b++) S[a * K + b] = OO[a * K + b] / ns - Om[a] * Om[b]; S[a * K + a] *= 1.01; S[a * K + a] += 1e-6; x[a] = -g[a]; }
    for (int col = 0; col < K; col++) {
      int piv = col; for (int r = col + 1; r < K; r++) if (fabs(S[r * K + col]) > fabs(S[piv * K + col])) piv = r;
      for (int k = 0; k < K; k++) swap(S[col * K + k], S[piv * K + k]); swap(x[col], x[piv]);
      if (fabs(S[col * K + col]) < 1e-14) { x[col] = 0; continue; }
      for (int r = 0; r < K; r++) if (r != col) { double fct = S[r * K + col] / S[col * K + col]; for (int k = col; k < K; k++) S[r * K + k] -= fct * S[col * K + k]; x[r] -= fct * x[col]; }
    }
    for (int a = 0; a < K; a++) if (fabs(S[a * K + a]) > 1e-14) x[a] /= S[a * K + a];
    double mx = 0; for (double z : x) mx = max(mx, fabs(z));
    double scale = mx * lr > 0.15 ? 0.15 / (mx * lr) : 1;
    for (int a = 0; a < K; a++) v[a] += lr * scale * x[a];
  }
}
