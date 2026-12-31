// Proved lower bound for one electron on any Holstein ring with N >= 2L+3 sites.  As window.cpp, but the kept
// configurations are chosen by a cost per phonon that depends on the distance, so L can be larger.
// Proof: README.md, "The window with costs".  With q = 0 it gives an upper bound (N >= 2L+1).
// usage: costs w g Q T0 iterations q c1 c2 ... cL     keeps sum of c_d n_d <= Q, with any n0 (tabulated to T0)
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <vector>
using namespace std;
typedef int64_t I;
static int L, K, Q, T0, cost_[64];
static double w, g;
static vector<vector<I>> cnt;           // cnt[k][b]: configurations of sites k.. with cost <= b
static vector<vector<vector<I>>> pre;   // pre[k][b][v]: those with n_k < v
static double root[1024];
static double f0, slope, u_, nstar;
static inline double U(int n) { return n > nstar ? u_ * (n - nstar) : 0; }
static double onesite[301];  // amplitudes of the last one_site() call
static double one_site(double sl, double u, double ns) {
  // Smallest local energy of A(n) for w n - U(n) - 2 / (1 + (w - sl) n), coupled by g sqrt(n).
  const int T = 300; static double B[T + 1], D[T + 1]; double* A = onesite;
  double cc = 2 * g / (w - u);  // beyond T, A(n+1) / A(n) = cc / sqrt(n+1), local energy > 0
  for (int n = 0; n <= T; n++) D[n] = w * n - (n > ns ? u * (n - ns) : 0) - 2 / (1 + (w - sl) * n);
  D[T] -= g * cc;
  double e = -g * g / (w - u) - 2.1;  // below the answer: shifted oscillator, hopping at most 2
  for (int n = 0; n <= T; n++) A[n] = 1;
  double lo = -1e300;
  for (int it = 0; it < 60; it++) {
    // solve (D - e - coupling) B = A by elimination; every pivot is positive when e is below the answer
    static double piv[T + 1], y[T + 1]; bool good = true;
    piv[0] = D[0] - e; y[0] = A[0];
    for (int n = 1; n <= T; n++) { double b = g * sqrt((double)n); piv[n] = D[n] - e - b * b / piv[n - 1]; y[n] = A[n] + b * y[n - 1] / piv[n - 1]; if (piv[n] <= 0) good = false; }
    if (piv[0] <= 0) good = false;
    if (!good) break;
    B[T] = y[T] / piv[T];
    for (int n = T - 1; n >= 0; n--) B[n] = (y[n] + g * sqrt(n + 1.0) * B[n + 1]) / piv[n];
    double m = 0; for (int n = 0; n <= T; n++) m = max(m, B[n]);
    double low = 1e300;
    for (int n = 0; n <= T; n++) A[n] = max(B[n] / m, 1e-280);
    for (int n = 0; n <= T; n++) {
      double v = D[n], q = 0;
      if (n < T) q += g * sqrt(n + 1.0) * A[n + 1] / A[n];
      if (n) q += g * sqrt((double)n) * A[n - 1] / A[n];
      low = min(low, v - q - 1e-12 * (1 + fabs(v) + q));
    }
    if (it == 0 || low > lo) lo = low;
    if (low - 1e-7 > e) e = low - 1e-7;
  }
  // Beyond T: at n = T + 1 the local energy is the expression below, and it grows with n.
  double n = T + 1, tail = w * n - (n > ns ? u * (n - ns) : 0) - 2 - g * cc - g * n / cc;
  if (!(tail > lo + 1e-6)) return -1e300;
  return lo;
}



static inline int left(const int* n) { int b = Q; for (int k = 0; k < K - 1; k++) b -= cost_[k] * n[k]; return b; }
static inline bool kept(const int* n) { return left(n) >= 0; }
static inline I rank_of(const int* n) {
  I r = 0; int b = Q;
  for (int k = 0; k < K - 1; k++) { r += pre[k][b][n[k]]; b -= cost_[k] * n[k]; }
  return r + n[K - 1];
}
static void unrank(I r, int* n) {
  int b = Q;
  for (int k = 0; k < K - 1; k++) { auto& p = pre[k][b]; int v = 0; while (v + 1 < (int)p.size() && p[v + 1] <= r) v++; n[k] = v; r -= p[v]; b -= cost_[k] * v; }
  n[K - 1] = (int)r;
}
// Site order: -L..-1, then 1..L, then the electron's site 0 last, so that n0 runs along memory.
static inline int shift(const int* n, int dir, int* s) {  // returns the number that leaves the window
  const int Z = K - 1;
  if (dir > 0) {
    int lost = n[Z - 1];
    for (int k = Z - 1; k > L; k--) s[k] = n[k - 1];
    s[L] = n[Z]; s[Z] = n[L - 1];
    for (int k = L - 1; k > 0; k--) s[k] = n[k - 1];
    s[0] = 0; return lost;
  }
  int lost = n[0];
  for (int k = 0; k + 1 < L; k++) s[k] = n[k + 1];
  s[L - 1] = n[Z]; s[Z] = n[L];
  for (int k = L; k + 1 < Z; k++) s[k] = n[k + 1];
  s[Z - 1] = 0; return lost;
}
// One line = all n0 at fixed other phonons: body(n with n0 = 0, first index, line number)
template <class B> static void lines(I count, B body) {
  const I block = 512, wide = T0 + 1;
#pragma omp parallel for schedule(dynamic)
  for (I c = 0; c < (count + block - 1) / block; c++) {
    int n[64]; I l = c * block; unrank(l * wide, n); int b = left(n);
    for (I e = min(count, l + block); l < e; l++) {
      n[K - 1] = 0; body(n, l * wide, l);
      int k = K - 2;                      // lexicographic successor
      while (k >= 0 && b < cost_[k]) { b += cost_[k] * n[k]; n[k] = 0; k--; }
      if (k < 0) break;
      n[k]++; b -= cost_[k];
    }
  }
}
int main(int argc, char** argv) {
  if (argc < 8) return 1;
  w = atof(argv[1]); g = atof(argv[2]); Q = atoi(argv[3]); T0 = atoi(argv[4]); int iters = atoi(argv[5]);
  double q1 = atof(argv[6]); bool upper = q1 == 0;
  L = argc - 7; K = 2 * L + 1; if (L < 2 || T0 > 250) return 1;
  for (int d = 1; d <= L; d++) cost_[L - d] = cost_[L - 1 + d] = atoi(argv[6 + d]);
  cnt.assign(K, vector<I>(Q + 1, T0 + 1)); pre.assign(K - 1, vector<vector<I>>(Q + 1));
  for (int k = K - 2; k >= 0; k--) for (int b = 0; b <= Q; b++) {
    I s = 0; pre[k][b].push_back(0);
    for (int v = 0; v * cost_[k] <= b; v++) { s += cnt[k + 1][b - v * cost_[k]]; pre[k][b].push_back(s); }
    cnt[k][b] = s;
  }
  for (int k = 0; k < 1024; k++) root[k] = sqrt((double)k);
  const I dim = cnt[0][Q], count = dim / (T0 + 1); const int Z = K - 1;
  if (cost_[L] * (T0 + 1) <= Q) return 1;   // then no hop connects kept configurations with n0 > T0 to kept ones
  // Outside the kept set the others cost Q + 1 or more, and H >= floor.  d is the smallest floor there.
  double d = -1e300, best[2] = {0, 0}, far = 1e300;
  for (int j = 2; j <= L; j++) far = min(far, w / cost_[L - j]);
  for (int is = 0; is < 40; is++) {
    slope = w * is / 40; f0 = one_site(slope, 0, 0);
    double low = f0 + min(slope / cost_[L], far) * (Q + 1);
    if (low > d) { d = low; best[0] = f0; best[1] = slope; }
  }
  f0 = best[0]; slope = best[1]; u_ = 0;
  auto floor_ = [&](const int* n) {
    double f = f0;
    for (int k = 0; k < Z; k++) f += (k == L - 1 || k == L ? slope : w) * n[k];
    return f - 1e-10;
  };
  // An outside configuration has at most two kept neighbours, one per hop (its n0 ladder stays outside, as the cost
  // ignores n0).  Each may use half of floor - T.
  vector<double> F(dim), G(dim), B(256, 0.0);
  double E = one_site(0, 0, 0), analytic = E;
  E = min(E, d - 0.05);
  for (int k = 0; k < 256; k++) B[k] = k ? max(onesite[k] / onesite[0] / (1 + w * k) * q1, 1e-200) : 1;
  lines(count, [&](const int* n, I i0, I) {
    double lg = 0;
    for (int k = 0; k < Z; k++) lg += log(upper ? pow(0.3, n[k]) : B[n[k]]);
    for (int m = 0; m <= T0; m++) F[i0 + m] = exp(max(lg + log(onesite[m] / onesite[0]), -500.0));
  });
  auto hop = [&](const int* n, int dir, I i, double T) {  // worst case over the phonons k that come back
    int s[64], lost = shift(n, dir, s), edge = dir > 0 ? 0 : K - 2;
    if (upper) return !lost && kept(s) ? F[rank_of(s)] : 0.0;
    double m = 0;
    for (int k = 0;; k++) {
      s[edge] = k;
      if (!kept(s)) return max(m, (1 / (0.5 * (floor_(s) + w * lost - T)) - w * k * (1 - 1e-13)) * F[i]);
      m = max(m, B[lost] / B[k] * F[rank_of(s)] - w * k * (1 - 1e-13) * F[i]);
    }
  };
  // Beyond T0, F(n0) / F(n0 - 1) = tail / sqrt(n0): the step up from T0 costs g tail.
  const double tail = 1.5 * g / w, top = upper ? 0 : g * tail;
  double cap = 0.2, last = 0;
  for (int it = 0; it < iters; it++) {
    double push = 0, num = 0, den = 0, gg = 0;
    vector<double> part(count);
    lines(count, [&](const int* n0, I i0, I l) {
      int n[64], rest = 0; copy(n0, n0 + K, n); for (int k = 0; k < Z; k++) rest += n[k];
      double piv[256], y[256], h[256], p = 0;
      for (int m = 0; m <= T0; m++) {
        n[Z] = m;
        double b = g * root[m], diag = w * (rest + m) - E - (m == T0 ? top : 0);
        double rhs = hop(n, 1, i0 + m, E) + hop(n, -1, i0 + m, E);
        piv[m] = max(diag - (m ? b * b / piv[m - 1] : 0), 1e-3); h[m] = rhs; y[m] = rhs + (m ? b * y[m - 1] / piv[m - 1] : 0);
      }
      G[i0 + T0] = y[T0] / piv[T0];
      for (int m = T0 - 1; m >= 0; m--) G[i0 + m] = (y[m] + g * root[m + 1] * G[i0 + m + 1]) / piv[m];
      for (int m = 0; m <= T0; m++) p += h[m] * G[i0 + m];
      part[l] = p;
    });
    for (double p : part) push += p;
#pragma omp parallel for reduction(+ : num, den, gg)
    for (I i = 0; i < dim; i++) { num += G[i] * F[i]; den += F[i] * F[i]; gg += G[i] * G[i]; }
    double q = num / den, step = (1 - q) * push / gg;
    if (it % 4 == 3) {
      if (step * last < 0) cap = max(0.3 * min(cap, fabs(step)), 1e-12); else if (fabs(step) > cap) cap *= 1.5;
      E = min(min(E + max(-cap, min(cap, step)), -g * g / w - 0.005), d - 0.05);
      last = step;
    }
#pragma omp parallel for
    for (I i = 0; i < dim; i++) F[i] = max(0.4 * F[i] + 0.6 * G[i] / q, 1e-290);
    if (it % 20 == 19) fprintf(stderr, "  %d E %.10f step %.1e\n", it + 1, E, step);
    if (it % 4 == 3 && it > 20 && fabs(step) < 1e-11) break;
  }
  printf("w %g g %.15g L %d Q %d T0 %d dim %ld outside %.4f one-site %.8f\n", w, g, L, Q, T0, (long)dim, d, analytic);
  double T = upper ? 0 : min(E + 1e-7, d - 0.04);
  lines(count, [&](const int* n0, I i0, I) {
    int n[64], rest = 0; copy(n0, n0 + K, n); for (int k = 0; k < Z; k++) rest += n[k];
    for (int m = 0; m <= T0; m++) {
      n[Z] = m; I i = i0 + m;
      double a = hop(n, 1, i, T) + hop(n, -1, i, T), v = w * (rest + m);
      if (m) a += g * root[m] * F[i - 1];
      if (m < T0) a += g * root[m + 1] * F[i + 1];
      if (upper) { G[i] = F[i] * (v * F[i] - a); continue; }
      a = a / F[i] + (m == T0 ? top : 0);
      G[i] = v - a - 1e-12 * (1 + v + a);
    }
  });
  if (upper) {
    long double x = 0, y = 0;
#pragma omp parallel for reduction(+ : x, y)
    for (I i = 0; i < dim; i++) { x += G[i]; y += (long double)F[i] * F[i]; }
    printf("upper %.10f\n", (double)(x / y) + 1e-10);
    return 0;
  }
  double low = T, n = T0 + 1;            // all configurations with n0 > T0: local energy at least
  if (w * n - g * n / tail - g * tail - 2 / (0.5 * (d - T)) < T) return 1;
#pragma omp parallel for reduction(min : low)
  for (I i = 0; i < dim; i++) low = min(low, G[i]);
  printf("lower %.10f (T %.10f)\n", low, T);
}
