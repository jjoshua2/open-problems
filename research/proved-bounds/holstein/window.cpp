// Proved lower bound for one electron on any Holstein ring with N >= 2L+3 sites, from the phonons
// within L sites of the electron.  Same Hamiltonian as polaron.cpp.  Proof: README.md, "The window".
// With q = 0 it instead gives an upper bound: the energy of the best state without phonons outside.
// usage: window w g L M iterations [far tilt [p q]]     keeps at most M phonons in the window
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <vector>
using namespace std;
typedef int64_t I;
static int L, K, M;
static double w, g;
static vector<vector<I>> below;  // below[k][m]: configurations of k sites with total <= m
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


static inline I rank_of(const int* n) {  // lexicographic
  I r = 0; int m = M;
  for (int k = 0; k < K; k++) { const I* b = below[K - k].data(); r += b[m] - b[m - n[k]]; m -= n[k]; }
  return r;
}
static void unrank(I r, int* n) {
  int m = M;
  for (int k = 0; k < K; k++) { const I* b = below[K - 1 - k].data(); int v = 0; while (r >= b[m - v]) { r -= b[m - v]; v++; } n[k] = v; m -= v; }
}
static inline void next_config(int* n, int& tot) {
  if (tot < M) { n[K - 1]++; tot++; return; }
  int k = K - 1; while (k >= 0 && !n[k]) k--;
  if (k <= 0) return;
  tot -= n[k]; n[k] = 0; n[k - 1]++; tot++;
}
template <class B> static void each(I dim, B body) {
  const I block = 1 << 13;
#pragma omp parallel for schedule(dynamic)
  for (I b = 0; b < (dim + block - 1) / block; b++) {
    int n[64], tot = 0; I r = b * block; unrank(r, n);
    for (int k = 0; k < K; k++) tot += n[k];
    for (I e = min(dim, r + block); r < e; r++) { body(n, tot, r); next_config(n, tot); }
  }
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
int main(int argc, char** argv) {
  if (argc < 6) return 1;
  w = atof(argv[1]); g = atof(argv[2]); L = atoi(argv[3]); M = atoi(argv[4]); int iters = atoi(argv[5]);
  double sigma = argc > 6 ? atof(argv[6]) : 0, back = w - sigma;   // proves H >= bound + sigma * far phonons
  double p = argc > 7 ? atof(argv[7]) : 1, q1 = argc > 8 ? atof(argv[8]) : 1;
  bool upper = q1 == 0;
  if (L < 1 || M > 250) return 1;
  K = 2 * L + 1;
  below.assign(K + 1, vector<I>(M + 1, 1));
  for (int k = 1; k <= K; k++) for (int m = 0; m <= M; m++) below[k][m] = below[k - 1][m] + (m ? below[k][m - 1] : 0);
  for (int k = 0; k < 1024; k++) root[k] = sqrt((double)k);
  I dim = below[K][M];
  // A hop that brings k phonons back and overfills the window is split off: the window side pays
  // back k + (beta if k <= 3), the other side pays the inverse.  The first part is covered by the
  // energy of the k phonons, the second is charged to configurations with at least M - 2 phonons.
  const double beta = 1.5;
  auto price = [&](int k) { return k ? 1 / (back * k + (k <= 3 ? beta : 0)) : 0.0; };
  // One phonon more at an edge must not lower (floor - price), so that totals above M + 1 need no check.
  auto steady = [&](double se) { for (int k = 1; k <= 8; k++) if (price(k) - price(k - 1) > se) return false; return true; };
  // Floor for configurations with more than M phonons in the window, minus the price of the hops there.
  double d = -1e300, best[4] = {0, 0, 0, 0};
  for (int is = 0; is < 20; is++) for (int iu = 0; iu < 10; iu++) for (int in = 0; in < 16; in++) {
    slope = w * is / 20; u_ = w * iu / 10; nstar = g * g / (w * w) + in * 0.5 * g / w; f0 = one_site(slope, u_, nstar);
    double low = 1e300, se = L == 1 ? slope : w;
    if (!steady(se)) continue;
    for (int n = 0; n <= M + 1; n++) for (int k = 0; k <= M + 1 - n; k++) for (int j = 0; j <= min(k, M + 1 - n - k); j++)
      low = min(low, f0 + U(n) + se * (k + j) - price(k) - price(j) + slope * (M + 1 - n - k - j));
    if (low > d) { d = low; best[0] = f0; best[1] = slope; best[2] = u_; best[3] = nstar; }
  }
  f0 = best[0]; slope = best[1]; u_ = best[2]; nstar = best[3];
  auto charge = [&](const int* n, double T) {  // eliminate the configuration with one more phonon at 0
    double fl = f0 + U(n[K - 1] + 1);
    for (int k = 0; k < K - 1; k++) fl += (k == L - 1 || k == L ? slope : w) * n[k];
    fl -= price(n[0]) + price(n[K - 2]);
    return g * g * (n[K - 1] + 1) / (fl - T);
  };
  vector<double> F(dim), G(dim), B(M + 1, 0.0);
  double E = one_site(sigma, 0, 0), analytic = E;
  // Weights of the phonons outside: the one-site solution, times q p^k.
  for (int k = 0; k <= M; k++) B[k] = k ? onesite[k] / onesite[0] / (1 + back * k) * q1 * pow(p, k) : 1;
  each(dim, [&](const int* n, int tot, I i) {
    double lg = 0;
    for (int k = 0; k < K; k++) lg += log(k == K - 1 ? onesite[n[k]] / onesite[0] : upper ? pow(0.3, n[k]) : B[n[k]]);
    F[i] = exp(max(lg, -500.0));
  });
  auto ladder = [&](const int* n, int tot, I i) {
    return (tot < M ? g * root[n[K - 1] + 1] * F[i + 1] : 0) + (n[K - 1] ? g * root[n[K - 1]] * F[i - 1] : 0);
  };
  auto hop = [&](const int* n, int tot, int dir, I i) {  // best response over returning phonons
    int s[64], lost = shift(n, dir, s), edge = dir > 0 ? 0 : K - 2; double m = 0;
    if (upper) return lost ? 0.0 : F[rank_of(s)];
    for (int k = 0; k <= M - tot + lost; k++) { s[edge] = k; m = max(m, B[lost] / B[k] * F[rank_of(s)] - back * k * (1 - 1e-13) * F[i]); }
    return m;
  };
  vector<I> lines;  // first index of each run in n0
  { int n[64] = {0}, tot = 0; for (I i = 0; i < dim;) { lines.push_back(i); int len = M - tot + 1; i += len; n[K - 1] = len - 1; tot = M; next_config(n, tot); } }
  double cap = 0.2, last = 0;
  for (int it = 0; it < iters; it++) {
    // New F: hops from the old F, the n0 ladder solved exactly (positive elimination).
    double push = 0;
#pragma omp parallel for schedule(dynamic, 256) reduction(+ : push)
    for (size_t l = 0; l < lines.size(); l++) {
      int n[64], rest = 0; I i0 = lines[l]; unrank(i0, n); for (int k = 0; k < K - 1; k++) rest += n[k];
      int len = M - rest + 1; double piv[256], y[256], h[256];
      for (int m = 0; m < len; m++) {
        n[K - 1] = m;
        double diag = w * (rest + m) - (rest + m >= M - 2 && !upper ? 2 * beta : 0) - (m == len - 1 && !upper ? charge(n, min(E, d - 0.5)) : 0) - E;
        double rhs = hop(n, rest + m, 1, i0 + m) + hop(n, rest + m, -1, i0 + m), b = g * root[m];
        piv[m] = max(diag - (m ? b * b / piv[m - 1] : 0), 1e-3); h[m] = rhs; y[m] = rhs + (m ? b * y[m - 1] / piv[m - 1] : 0);
      }
      G[i0 + len - 1] = y[len - 1] / piv[len - 1];
      for (int m = len - 2; m >= 0; m--) G[i0 + m] = (y[m] + g * root[m + 1] * G[i0 + m + 1]) / piv[m];
      for (int m = 0; m < len; m++) push += h[m] * G[i0 + m];
    }
    double num = 0, den = 0, gg = 0;
#pragma omp parallel for reduction(+ : num, den, gg)
    for (I i = 0; i < dim; i++) { num += G[i] * F[i]; den += F[i] * F[i]; gg += G[i] * G[i]; }
    double q = num / den, step = (1 - q) * push / gg;  // first-order change of E that makes q = 1
    if (it % 8 == 7) {
      if (step * last < 0) cap = max(0.3 * min(cap, fabs(step)), 1e-12);  // passed the answer: smaller steps
      else if (fabs(step) > cap) cap *= 1.5;
      E = min(E + max(-cap, min(cap, step)), -g * g / w - 0.02);  // stay below every n0 ladder
      last = step;
    }
#pragma omp parallel for
    for (I i = 0; i < dim; i++) F[i] = max(0.5 * F[i] + 0.5 * G[i] / q, 1e-290);
    if (it % 16 == 15) fprintf(stderr, "  %d E %.10f step %.1e\n", it + 1, E, step);
    if (it % 8 == 7 && fabs(step) < 1e-11) break;
  }
  if (upper) {
    each(dim, [&](const int* n, int tot, I i) { G[i] = F[i] * (w * tot * F[i] - ladder(n, tot, i) - hop(n, tot, 1, i) - hop(n, tot, -1, i)); });
    long double x = 0, y = 0;
#pragma omp parallel for reduction(+ : x, y)
    for (I i = 0; i < dim; i++) { x += G[i]; y += (long double)F[i] * F[i]; }
    printf("w %g g %.15g L %d M %d dim %ld\nupper %.10f\n", w, g, L, M, (long)dim, (double)(x / y) + 1e-10);
    return 0;
  }
  double T = min(E + 1e-6, d - 0.5);  // elimination energy; the bound proved is min(T, local energies)
  each(dim, [&](const int* n, int tot, I i) {
    double a = (ladder(n, tot, i) + hop(n, tot, 1, i) + hop(n, tot, -1, i)) / F[i], v = w * tot;
    if (tot >= M - 2) a += 2 * beta;
    if (tot == M) a += charge(n, T);
    G[i] = v - a - 1e-12 * (1 + v + a);
  });
  double low = T;
#pragma omp parallel for reduction(min : low)
  for (I i = 0; i < dim; i++) low = min(low, G[i]);
  printf("w %g g %.15g L %d M %d tilt %g dim %ld outside %.4f one-site %.8f\nlower %.10f (T %.10f)\n", w, g, L, M, sigma, (long)dim, d, analytic, low, T);
}
