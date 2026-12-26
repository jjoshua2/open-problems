// The same function as state.py (JAX), for CPUs: eight configurations at a time, one matrix inverse each.  Used here to run the verifier without a GPU.
//   g++ -O3 -march=native -ffast-math -fno-finite-math-only -fopenmp -shared -fPIC -o libstate.so state.cpp
//   --state c:libstate.so --params state.bin     (doubles: N, bonds, t, m, q, f[N*N], then the bonds as pairs)
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <vector>
#include <algorithm>
static int N, nb; static double T, Mm, Q; static std::vector<double> f; static std::vector<int> bi, bj;
constexpr int W = 8; typedef double V[W];
extern "C" int qmbl_init(const char *path) {
  FILE *h = std::fopen(path, "rb"); if (!h) return 1; double a[5]; if (std::fread(a, 8, 5, h) != 5) return 2; N = int(a[0]); nb = int(a[1]); T = a[2]; Mm = a[3]; Q = a[4];
  f.resize(size_t(N) * N); std::vector<double> b(2 * nb); if (std::fread(f.data(), 8, f.size(), h) != f.size() || std::fread(b.data(), 8, b.size(), h) != b.size()) return 3; std::fclose(h); bi.resize(nb); bj.resize(nb); for (int k = 0; k < nb; k++) { bi[k] = int(b[2 * k]); bj[k] = int(b[2 * k + 1]); } return 0;
}
static inline void axpy(int n, V *__restrict y, const V *__restrict x, const double *__restrict g) { for (int k = 0; k < n; k++) {
#pragma omp simd
  for (int l = 0; l < W; l++) y[k][l] -= g[l] * x[k][l]; } }
// c = c + s a b, n x n x W, two rows of a at a time per output row block of 4 terms
static void mul(int n, const V *a, const V *b, V *c, double s) {
  for (int i = 0; i < n; i++) { V *ci = c + i * n; int k = 0;
    for (; k + 4 <= n; k += 4) { const double *a0 = a[i * n + k], *a1 = a[i * n + k + 1], *a2 = a[i * n + k + 2], *a3 = a[i * n + k + 3]; const V *b0 = b + k * n, *b1 = b0 + n, *b2 = b1 + n, *b3 = b2 + n;
      for (int j = 0; j < n; j++) {
#pragma omp simd
        for (int l = 0; l < W; l++) ci[j][l] += s * (a0[l] * b0[j][l] + a1[l] * b1[j][l] + a2[l] * b2[j][l] + a3[l] * b3[j][l]); } }
    for (; k < n; k++) { const double *a0 = a[i * n + k]; const V *b0 = b + k * n; for (int j = 0; j < n; j++) {
#pragma omp simd
        for (int l = 0; l < W; l++) ci[j][l] += s * a0[l] * b0[j][l]; } } }
}
extern "C" void logpsi(const int8_t *x, int nc, int ns, double *re, double *im) {
  const int n = N / 2;
#pragma omp parallel
  {
    std::vector<double> mem(size_t(n) * n * W * 6 + 64); V *base = reinterpret_cast<V *>((reinterpret_cast<uintptr_t>(mem.data()) + 63) & ~uintptr_t(63)); V *D = base, *U = D + n * n, *X = U + n * n, *Y = X + n * n, *Z = Y + n * n, *G = Z + n * n;
    std::vector<int> up(n * W), dn(n * W), pos(size_t(N) * W), piv(n * W);
#pragma omp for schedule(static)
    for (int g = 0; g < (nc + W - 1) / W; g++) {
      double lg[W]; int odd[W];
      for (int l = 0; l < W; l++) { const int8_t *y = x + size_t(std::min(g * W + l, nc - 1)) * ns; int a = 0, b = 0; odd[l] = 0; lg[l] = 0; for (int i = 0; i < N; i++) if (y[i] > 0) { up[a * W + l] = i; pos[i * W + l] = a++; odd[l] += i; } else { dn[b * W + l] = i; pos[i * W + l] = b++; }
        for (int r = 0; r < n; r++) { const double *fu = &f[size_t(up[r * W + l]) * N], *fd = &f[size_t(dn[r * W + l]) * N]; for (int c = 0; c < n; c++) { D[r * n + c][l] = fu[dn[c * W + l]]; U[r * n + c][l] = fu[up[c * W + l]]; G[r * n + c][l] = fd[dn[c * W + l]]; Z[r * n + c][l] = fd[up[c * W + l]]; } } }
      // in-place Gauss-Jordan inverse with row pivoting per configuration
      for (int c = 0; c < n; c++) { double e[W];
        for (int l = 0; l < W; l++) { int p = c; double best = std::fabs(D[c * n + c][l]); for (int r = c + 1; r < n; r++) { double v = std::fabs(D[r * n + c][l]); if (v > best) { best = v; p = r; } } piv[c * W + l] = p; if (p != c) { odd[l]++; for (int k = 0; k < n; k++) std::swap(D[c * n + k][l], D[p * n + k][l]); } double d = D[c * n + c][l]; lg[l] += std::log(std::fabs(d)); odd[l] += d < 0; e[l] = 1 / d; D[c * n + c][l] = 1; }
        V *dc = D + c * n; for (int k = 0; k < n; k++) for (int l = 0; l < W; l++) dc[k][l] *= e[l];
        for (int r = 0; r < n; r++) if (r != c) { alignas(64) double h[W]; for (int l = 0; l < W; l++) { h[l] = D[r * n + c][l]; D[r * n + c][l] = 0; } axpy(n, D + r * n, dc, h); } }
      for (int c = n - 1; c >= 0; c--) for (int l = 0; l < W; l++) { int p = piv[c * W + l]; if (p != c) for (int r = 0; r < n; r++) std::swap(D[r * n + c][l], D[r * n + p][l]); }
      std::fill(&X[0][0], &X[0][0] + size_t(n) * n * W, 0.); std::fill(&Y[0][0], &Y[0][0] + size_t(n) * n * W, 0.);
      mul(n, G, D, X, 1); mul(n, D, U, Y, 1); mul(n, X, U, Z, -1);          // X = f_dd B, Y = B f_uu, Z = f_du - X f_uu
      for (int l = 0; l < W; l++) { size_t k = size_t(g) * W + l; if (k >= size_t(nc)) break; const int8_t *y = x + k * ns; double u = -Mm, R = 0;
        for (int b = 0; b < nb; b++) { int i = bi[b], j = bj[b]; if (y[i] == y[j]) { u += .25; continue; } if (y[i] < 0) std::swap(i, j); int c = pos[j * W + l] * n + pos[i * W + l]; double h = -.5 * (X[c][l] * Y[c][l] + D[c][l] * Z[c][l]); u += h - .25; R += h * h; }
        double a = 1 / (1 + (R / Q) * (R / Q)), F = 1 - T * (1 - a) * u; odd[l] += F < 0; re[k] = lg[l] - T * a * u + std::log(std::fabs(F)); im[k] = (odd[l] & 1) ? M_PI : 0; }
    }
  }
}
