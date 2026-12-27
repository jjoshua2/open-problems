// Striped-Marshall sign times a long-range spin Jastrow for the square J1-J2 model, with the local energy and (H^2 psi)/psi.
// psi(x) = sigma(x) exp( sum_{i<j} v_ij s_i s_j ),  s = +-1.  sigma = (-1)^{number of up spins on odd columns} (stripes along y, orient 0)
// or on odd rows (stripes along x, orient 1); orient 2: no sign; orient 3: checkerboard Marshall (-1)^{up on x+y odd}.
// H = sum_b J_b S_i.S_j (S.S units).
#include <cmath>
#include <vector>
#include <random>
#include <cstring>
using std::vector;
static int N, NB, ORIENT, L;
static vector<int> BI, BJ, SGN; static vector<double> JJ;
static vector<double> V;           // N x N symmetric, zero diagonal
static vector<int> FLIP;          // sign change of sigma when the spins of bond b are exchanged

extern "C" void setup(int n, int nb, const int *bi, const int *bj, const double *J, int orient) {
  N = n; NB = nb; ORIENT = orient; L = (int)std::lround(std::sqrt((double)n));
  BI.assign(bi, bi + nb); BJ.assign(bj, bj + nb); JJ.assign(J, J + nb); V.assign((size_t)n * n, 0.); SGN.resize(n); FLIP.resize(nb);
  for (int i = 0; i < n; i++) { int x = i / L, y = i % L;
    if (orient == 0) SGN[i] = x & 1; else if (orient == 1) SGN[i] = y & 1; else if (orient == 3) SGN[i] = (x + y) & 1; else SGN[i] = 0; }
  for (int b = 0; b < nb; b++) FLIP[b] = (SGN[BI[b]] != SGN[BJ[b]]) ? -1 : 1;
}
extern "C" void setv(const double *v) { std::memcpy(V.data(), v, V.size() * sizeof(double)); }

static int signof(const int *s) { int c = 0; for (int i = 0; i < N; i++) if (SGN[i] && s[i] > 0) c++; return (c & 1) ? -1 : 1; }
static double logamp(const int *s) { double a = 0; for (int i = 0; i < N; i++) { double t = 0; const double *vi = &V[(size_t)i * N]; for (int j = i + 1; j < N; j++) t += vi[j] * s[j]; a += s[i] * t; } return a; }
static void fields(const int *s, double *h) { for (int i = 0; i < N; i++) { double t = 0; const double *vi = &V[(size_t)i * N]; for (int j = 0; j < N; j++) t += vi[j] * s[j]; h[i] = t; } }
static inline double logr_ex(const int *s, const double *h, int i, int j) { return -2.0 * s[i] * h[i] - 2.0 * s[j] * h[j] + 4.0 * V[(size_t)i * N + j] * s[i] * s[j]; }

// E_L only
static double eloc(const int *s, const double *h) {
  double e = 0;
  for (int b = 0; b < NB; b++) { int i = BI[b], j = BJ[b]; e += JJ[b] * 0.25 * s[i] * s[j];
    if (s[i] != s[j]) e += 0.5 * JJ[b] * FLIP[b] * std::exp(logr_ex(s, h, i, j)); }
  return e;
}

// out: E_L, W = (H^2 psi)/psi - E_L^2, log|psi|, sign.  ratios (signed psi(x_b)/psi) optional
static void local2(const int *s, double *out, double *ratios, bool want2) {
  vector<double> h(N); fields(s, h.data());
  double diag = 0, off = 0; vector<double> r(NB, 0.);
  for (int b = 0; b < NB; b++) { int i = BI[b], j = BJ[b]; diag += JJ[b] * 0.25 * s[i] * s[j];
    if (s[i] != s[j]) { r[b] = FLIP[b] * std::exp(logr_ex(s, h.data(), i, j)); off += 0.5 * JJ[b] * r[b]; } }
  double E = diag + off; out[0] = E; out[2] = logamp(s); out[3] = signof(s);
  if (ratios) std::memcpy(ratios, r.data(), NB * sizeof(double));
  if (!want2) { out[1] = 0; return; }
  double acc = diag * E; vector<int> t(s, s + N); vector<double> ht(N);
  for (int b = 0; b < NB; b++) { if (r[b] == 0) continue; int i = BI[b], j = BJ[b];
    t[i] = -s[i]; t[j] = -s[j]; fields(t.data(), ht.data()); acc += 0.5 * JJ[b] * r[b] * eloc(t.data(), ht.data()); t[i] = s[i]; t[j] = s[j]; }
  out[1] = acc - E * E;
}

extern "C" void evaluate(int n, const int *X, int want2, double *out, double *ratios) {
  for (int k = 0; k < n; k++) local2(X + (size_t)k * N, out + 4 * k, ratios ? ratios + (size_t)k * NB : nullptr, want2);
}

// Metropolis sampling by exchanging an up and a down spin.  mode 0: sample |psi|^2; mode 1: sample |Psi|^2 with the polynomial
// two-step factor F = 1 - t (E - m) + s (W - w + (E - m)^2).  Records configurations every 'thin' sweeps after burn.
// xs: (C, count, N); out (C, count, 4) of the host; fac (C, count) = F; acc (C)
extern "C" void sample(int C, const int *X0, long seed, int burn, int count, int thin, int mode, const double *tw, int *Xf, double *xs, double *out, double *fac, double *acc) {
  std::memcpy(Xf, X0, (size_t)C * N * sizeof(int));
  double t = tw[0], m = tw[1], s = tw[2], w = tw[3];
  #pragma omp parallel for schedule(dynamic)
  for (int c = 0; c < C; c++) {
    std::mt19937_64 rng(seed * 1000003LL + c * 7919 + 17); std::uniform_real_distribution<double> U(0, 1);
    vector<int> x(Xf + (size_t)c * N, Xf + (size_t)c * N + N), y(N); vector<double> h(N), hy(N), o(4), oy(4);
    vector<int> up, dn; for (int i = 0; i < N; i++) (x[i] > 0 ? up : dn).push_back(i);
    fields(x.data(), h.data());
    auto logw = [&](const vector<int> &z, const vector<double> &hz, double &lw, double *oo, double *ff) {
      if (mode == 0) { lw = logamp(z.data()); if (oo) { local2(z.data(), oo, nullptr, false); } if (ff) *ff = 1; return true; }
      local2(z.data(), oo, nullptr, true); double u = oo[0] - m; double F = 1 - t * u + s * (oo[1] - w + u * u); if (ff) *ff = F;
      if (F == 0) return false; lw = oo[2] + std::log(std::fabs(F)); return true; };
    double lw, F; double oo[4]; logw(x, h, lw, oo, &F);
    long acc_n = 0, tot = 0; int got = 0;
    long steps = (long)N; // one sweep = N proposals
    for (long it = 0; it < (long)(burn + count * thin) * steps; it++) {
      int a = rng() % up.size(), b = rng() % dn.size(); int i = up[a], j = dn[b];
      y = x; y[i] = -x[i]; y[j] = -x[j]; fields(y.data(), hy.data());
      double lwy, Fy, ooy[4]; bool ok = logw(y, hy, lwy, ooy, &Fy);
      tot++;
      if (ok && std::log(U(rng)) < 2 * (lwy - lw)) { x.swap(y); h.swap(hy); lw = lwy; F = Fy; std::memcpy(oo, ooy, sizeof oo); up[a] = j; dn[b] = i; acc_n++; }
      long sw = it / steps;
      if (it % steps == steps - 1 && sw >= burn && (sw - burn) % thin == 0 && got < count) {
        double o2[4]; local2(x.data(), o2, nullptr, true);
        std::memcpy(&out[((size_t)c * count + got) * 4], o2, sizeof o2);
        double u = o2[0] - m; fac[(size_t)c * count + got] = mode == 0 ? 1 : 1 - t * u + s * (o2[1] - w + u * u);
        for (int q = 0; q < N; q++) xs[((size_t)c * count + got) * N + q] = x[q];
        got++;
      }
    }
    for (int q = 0; q < N; q++) Xf[(size_t)c * N + q] = x[q];
    acc[c] = (double)acc_n / tot;
  }
}
