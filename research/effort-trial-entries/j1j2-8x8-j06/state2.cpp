// log psi of a symmetric sum of projected pair states with a neural factor, followed by one step of the Hamiltonian,
// for the 8x8 periodic J1-J2 magnet (64 spins, 32 up).
//   psi(x) = sum_k sum_g s(y) det[f_k(u_a, d_b)] exp( 1/2 sum v_k(i,j) y_i y_j + sum_h log 2cosh(sum_i W_k(h,i) y_i) ),  y = g x
//   u, d: sorted up and down sites of y;  s(y) = (-1)^(sum of up sites)
//   phi(x) = psi(x) [1 - a (e(x) - m)],  e(x) = (H psi)(x) / psi(x), H in Pauli units;  a = 0 gives psi itself.
// Two code paths with the same formula: AVX-512 (fast.cpp, single precision) and plain C++ (double precision, slower).
// Build: see build.sh
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#define CLONES __attribute__((target_clones("arch=x86-64-v4", "arch=x86-64-v3", "default")))
static const int N = 64, M = 32;
struct SComp { int G, H; std::vector<uint8_t> perm; std::vector<double> f, v, W, E, Ei; };
static std::vector<SComp> comps; static double A_ = 0, M_ = 0, J12[2] = {1, 0.6}; static int nimg = 0; static bool fast = false;
extern "C" { void *fast_new(int K, const int *G, const int *H, const uint8_t *perms, const double *J12); void fast_set(void *, int k, const double *f, const double *v, const double *W); void fast_run(void *, int n, const uint64_t *conf, double a, double m, double *la, double *sg); }
static void *eng = nullptr;
struct B2 { int i, j; double J; }; static std::vector<B2> bonds;

CLONES static void image(const SComp &C, int g, const int8_t *x, bool step, double &la, double &sg, double *rb /* per bond: psi_g(x')/psi_g(x) */) {
  alignas(64) double y[N], h[N], A[M][M], th[512], tt[512]; int u[M], d[M], pu[N], pd[N], a = 0, b = 0, par = 0; const uint8_t *pm = &C.perm[g * N];
  for (int i = 0; i < N; i++) y[pm[i]] = x[i];
  for (int i = 0; i < N; i++) if (y[i] > 0) { pu[i] = a; u[a++] = i; par ^= i & 1; } else { pd[i] = b; d[b++] = i; }
  for (int a = 0; a < M; a++) { const double *r = &C.f[u[a] * N]; for (int b = 0; b < M; b++) A[a][b] = r[d[b]]; }
  double det = 1, ld = 0; int piv[M];
  for (int k = 0; k < M; k++) {   // Gauss-Jordan inverse with row pivoting
    int p = k; double m = std::fabs(A[k][k]); for (int i = k + 1; i < M; i++) { double t = std::fabs(A[i][k]); if (t > m) { m = t; p = i; } }
    piv[k] = p; if (p != k) { for (int c = 0; c < M; c++) { double t = A[k][c]; A[k][c] = A[p][c]; A[p][c] = t; } det = -det; }
    double q = A[k][k]; if (std::fabs(q) < 1e-60) q = q < 0 ? -1e-60 : 1e-60; det *= q; double id = 1.0 / q; A[k][k] = 1; for (int c = 0; c < M; c++) A[k][c] *= id;
    for (int i = step ? 0 : k + 1; i < M; i++) if (i != k) { double t = A[i][k]; A[i][k] = 0; for (int c = 0; c < M; c++) A[i][c] -= t * A[k][c]; }
  }
  if (step) for (int k = M - 1; k >= 0; k--) if (piv[k] != k) for (int r = 0; r < M; r++) std::swap(A[r][k], A[r][piv[k]]);
  ld = std::log(std::fabs(det)); sg = det < 0 ? -1 : 1; if (par) sg = -sg;
  for (int i = 0; i < N; i++) h[i] = 0;
  for (int j = 0; j < N; j++) { const double *r = &C.v[j * N]; double s = y[j]; for (int i = 0; i < N; i++) h[i] += s * r[i]; }
  double q = 0; for (int i = 0; i < N; i++) q += h[i] * y[i];
  la = ld + 0.5 * q; double lc = 0;
  for (int m = 0; m < C.H; m++) { const double *w = &C.W[m * N]; double t = 0; for (int i = 0; i < N; i++) t += w[i] * y[i]; double z = std::fabs(t); lc += z + std::log1p(std::exp(-2 * z)); tt[m] = 1 / (1 + std::exp(-2 * t)); }
  la += lc; if (!step) return;
  alignas(64) double V[M][M];
  for (int b = 0; b < M; b++) { const double *r = &C.f[d[b] * N]; for (int c = 0; c < M; c++) V[b][c] = 0; for (int t = 0; t < M; t++) { double z = r[d[t]]; for (int c = 0; c < M; c++) V[b][c] += z * A[t][c]; } }
  for (size_t z = 0; z < bonds.size(); z++) {
    int i = pm[bonds[z].i], j = pm[bonds[z].j]; if (y[i] == y[j]) { rb[z] = 0; continue; } if (y[i] < 0) std::swap(i, j);
    int a = pu[i], b = pd[j]; const double *fi = &C.f[i * N]; double vq = 0, cb = 0; for (int t = 0; t < M; t++) { double w = fi[u[t]]; vq += V[b][t] * w; cb += A[b][t] * w; }
    double r = V[b][a] * cb + A[b][a] * (fi[j] - vq); r *= std::exp(-2 * (h[i] - h[j]) - 4 * C.v[i * N + j]);
    const double *Ei = &C.E[i * C.H], *Ji = &C.Ei[i * C.H], *Ej = &C.E[j * C.H], *Jj = &C.Ei[j * C.H]; double pr = 1;
    for (int m = 0; m < C.H; m++) pr *= tt[m] * Ji[m] * Ej[m] + (1 - tt[m]) * Ei[m] * Jj[m];
    rb[z] = -r * pr;
  }
}
extern "C" int qmbl_init(const char *path) {
  FILE *fp = fopen(path, "rb"); if (!fp) return 1; int K; if (fread(&K, 4, 1, fp) != 1 || fread(&A_, 8, 1, fp) != 1 || fread(&M_, 8, 1, fp) != 1) return 2; comps.clear(); nimg = 0;
  std::vector<int> G, H; std::vector<uint8_t> pp;
  for (int k = 0; k < K; k++) { SComp C; int gh[2]; if (fread(gh, 4, 2, fp) != 2) return 3; C.G = gh[0]; C.H = gh[1]; nimg += C.G; C.perm.resize(C.G * N); C.f.resize(N * N); C.v.resize(N * N); C.W.resize(C.H * N);
    if (fread(C.perm.data(), 1, C.G * N, fp) != size_t(C.G * N) || fread(C.f.data(), 8, N * N, fp) != size_t(N * N) || fread(C.v.data(), 8, N * N, fp) != size_t(N * N) || fread(C.W.data(), 8, C.H * N, fp) != size_t(C.H * N)) return 4;
    C.E.resize(N * C.H); C.Ei.resize(N * C.H); for (int i = 0; i < N; i++) for (int m = 0; m < C.H; m++) { C.E[i * C.H + m] = std::exp(2 * C.W[m * N + i]); C.Ei[i * C.H + m] = std::exp(-2 * C.W[m * N + i]); }
    G.push_back(C.G); H.push_back(C.H); pp.insert(pp.end(), C.perm.begin(), C.perm.end()); comps.push_back(C); }
  fclose(fp); bonds.clear();
  for (int x = 0; x < 8; x++) for (int y = 0; y < 8; y++) { auto s = [&](int a, int b) { return ((x + a + 8) % 8) * 8 + (y + b + 8) % 8; }; int nb[4] = {s(1, 0), s(0, 1), s(1, 1), s(1, -1)}; for (int t = 0; t < 4; t++) bonds.push_back({x * 8 + y, nb[t], J12[t / 2]}); }
  __builtin_cpu_init(); fast = __builtin_cpu_supports("x86-64-v4") && !getenv("STATE_PLAIN");
  if (fast) { eng = fast_new(K, G.data(), H.data(), pp.data(), J12); for (int k = 0; k < K; k++) fast_set(eng, k, comps[k].f.data(), comps[k].v.data(), comps[k].W.data()); }
  return 0;
}
extern "C" void logpsi(const int8_t *x, int n, int ns, double *re, double *im) {
  if (fast) {
    std::vector<uint64_t> c(n); for (int q = 0; q < n; q++) { uint64_t u = 0; for (int i = 0; i < N; i++) if (x[size_t(q) * ns + i] > 0) u |= 1ull << i; c[q] = u; }
    fast_run(eng, n, c.data(), A_, M_, re, im); for (int q = 0; q < n; q++) im[q] = im[q] < 0 ? M_PI : 0; return;
  }
#pragma omp parallel for schedule(dynamic, 4)
  for (int q = 0; q < n; q++) {
    const int8_t *y = x + size_t(q) * ns; std::vector<double> la(nimg), sg(nimg), rb(nimg * bonds.size()); double mx = -1e300; int z = 0;
    for (auto &C : comps) for (int g = 0; g < C.G; g++, z++) { image(C, g, y, A_ != 0, la[z], sg[z], &rb[z * bonds.size()]); mx = std::max(mx, la[z]); }
    double t = 0, off = 0, dg = 0; for (auto &b : bonds) dg += y[b.i] == y[b.j] ? b.J : -b.J;
    for (int i = 0; i < z; i++) { double w = sg[i] * std::exp(la[i] - mx); t += w; if (A_ != 0) for (size_t b = 0; b < bonds.size(); b++) off += w * 2 * bonds[b].J * rb[i * bonds.size() + b]; }
    t = (1 + A_ * M_ - A_ * dg) * t - A_ * off; re[q] = mx + std::log(std::fabs(t)); im[q] = t < 0 ? M_PI : 0;
  }
}
