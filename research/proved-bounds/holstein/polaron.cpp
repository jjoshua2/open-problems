// Two-sided proved bounds for one electron on an N-site Holstein ring.  See README.md for the proof.
// H = -sum(c+_i c_i+1 + h.c.) + w sum b+b - g sum n_i (b_i + b+_i)   (the sign of g is a gauge choice)
// Phonon positions are relative to the electron: the near sites -2..2, and the far ones.
// Kept space S: n0 <= T0 and s1 (n-1 + n1) + s2 (n-2 + n2) + sf (far phonons) <= Q.
// usage: polaron N w g T0 s1 s2 sf Q iterations          (N >= 6)
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <vector>
using namespace std;
typedef int64_t I;
static int N, P, Q, R, T0, sf, cost_[5];       // cost of near[k]; near = sites -2, -1, 1, 2, 0
static double w, g;
static I binom[128][40];
static vector<I> base_;                        // first index of each number of far phonons
static vector<vector<I>> cnt;                  // cnt[k][b]: near[k..4] with cost <= b
static vector<vector<vector<I>>> pre;          // pre[k][b][v] = sum_{v' < v} cnt[k+1][b - v' cost_k]
static double root[1024];

struct Conf { int near[5], r; int p[400]; };   // p: sorted far sites 3..N-3, stored as 0..P-1
static inline int budget(const Conf& x) {
  int b = Q - sf * x.r;
  for (int k = 0; k < 5; k++) b -= cost_[k] * x.near[k];
  return b;
}
static inline bool kept(const Conf& x) { return x.near[4] <= T0 && budget(x) >= 0; }
static inline I near_rank(const Conf& x, int b) {
  I i = 0;
  for (int k = 0; k < 5; k++) { i += pre[k][b][x.near[k]]; b -= cost_[k] * x.near[k]; }
  return i;
}
static inline I index_of(const Conf& x) {
  I k = 0;
  for (int i = 0; i < x.r; i++) k += binom[x.p[i] + i][i + 1];
  int b = Q - sf * x.r;
  return base_[x.r] + k * cnt[0][b] + near_rank(x, b);
}
// The electron hops: every phonon moves by dir relative to it.
static inline void shift(const Conf& x, int dir, Conf& y) {
  const int *n = x.near; int *m = y.near;
  y.r = 0;
  if (dir > 0) {
    m[1] = n[0]; m[4] = n[1]; m[2] = n[4]; m[3] = n[2]; m[0] = 0;
    if (P == 0) { m[0] = n[3]; return; }
    for (int i = 0; i < n[3]; i++) y.p[y.r++] = 0;
    for (int i = 0; i < x.r; i++) { if (x.p[i] == P - 1) m[0]++; else y.p[y.r++] = x.p[i] + 1; }
  } else {
    m[2] = n[3]; m[4] = n[2]; m[1] = n[4]; m[0] = n[1]; m[3] = 0;
    if (P == 0) { m[3] = n[0]; return; }
    for (int i = 0; i < x.r; i++) { if (x.p[i] == 0) m[3]++; else y.p[y.r++] = x.p[i] - 1; }
    for (int i = 0; i < n[0]; i++) y.p[y.r++] = P - 1;
  }
}
// H >= floor_(n) as a potential:
//   floor_ = f0 + slope (n-1 + n1) + w (all phonons further away) + u max(0, n0 - nstar).
// Proof: README.md, "The floor".  one_site() returns a proved f0 for given slope, u, nstar.
static double f0, slope, u_, nstar;
static inline double U(int n) { return n > nstar ? u_ * (n - nstar) : 0; }
static inline double floor_(const Conf& x) {
  return f0 + slope * (x.near[1] + x.near[2]) + w * (x.near[0] + x.near[3] + x.r) + U(x.near[4]);
}
static double one_site(double sl, double u, double ns) {
  // Smallest local energy of A(n) for w n - U(n) - 2 / (1 + (w - sl) n), coupled by g sqrt(n).
  const int T = 300; static double A[T + 1], B[T + 1], D[T + 1];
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

static vector<double> F;
// Sum of the off-diagonal terms acting on F at x.  A neighbour y outside S carries the value
// (sum over its kept neighbours) / (floor(y) - E), which is what eliminating the outside gives.
static inline double offdiag(const Conf& x, I i, bool outside, double E) {
  auto value = [&](const Conf& y) {
    double s = 0; Conf z;
    if (y.near[4] && y.near[4] - 1 <= T0 && budget(y) >= 0) { z = y; z.near[4]--; s += g * root[y.near[4]] * F[index_of(z)]; }
    for (int dir = -1; dir <= 1; dir += 2) { shift(y, dir, z); if (kept(z)) s += F[index_of(z)]; }
    return s / (floor_(y) - E);
  };
  double s = 0; Conf y; int n0 = x.near[4];
  for (int dir = -1; dir <= 1; dir += 2) {
    shift(x, dir, y);
    if (kept(y)) s += F[index_of(y)]; else if (outside) s += value(y);
  }
  if (n0) s += g * root[n0] * F[i - 1];
  if (n0 < T0) s += g * root[n0 + 1] * F[i + 1];
  else if (outside) { y = x; y.near[4]++; s += g * root[n0 + 1] * value(y); }
  return s;
}
static inline int phonons(const Conf& x) { return x.near[0] + x.near[1] + x.near[2] + x.near[3] + x.near[4] + x.r; }
template <class B> static void each(B body) {  // body(configuration, index)
  for (int r = 0; r <= R; r++) {
    I count = r ? binom[P + r - 1][r] : 1; int b = Q - sf * r; I width = cnt[0][b];
    vector<Conf> near(width);                  // all near parts, in rank order
    { Conf x; I i = 0; x.r = r;
      int n[5];
      for (n[0] = 0; cost_[0] * n[0] <= b; n[0]++) for (n[1] = 0; cost_[0] * n[0] + cost_[1] * n[1] <= b; n[1]++)
        for (n[2] = 0; cost_[0] * n[0] + cost_[1] * n[1] + cost_[2] * n[2] <= b; n[2]++)
          for (n[3] = 0; cost_[0] * n[0] + cost_[1] * n[1] + cost_[2] * n[2] + cost_[3] * n[3] <= b; n[3]++)
            for (n[4] = 0; n[4] <= T0; n[4]++) {
              for (int k = 0; k < 5; k++) x.near[k] = n[k];
              near[i++] = x;
            }
      if (i != width) abort(); }
    I chunk = max<I>(1, 20000 / width), step = 20000;
    if (width > step) chunk = 1;
    I pieces = (width + step - 1) / step;
#pragma omp parallel for collapse(2) schedule(dynamic)
    for (I c = 0; c < (count + chunk - 1) / chunk; c++) for (I q = 0; q < pieces; q++) {
      int p[64]; I k = c * chunk, rest = k; Conf x;
      for (int i = r - 1; i >= 0; i--) { int v = 0; while (v + 1 < P && binom[v + 1 + i][i + 1] <= rest) v++; p[i] = v; rest -= binom[v + i][i + 1]; }
      for (I e = min(count, k + chunk); k < e; k++) {
        I i0 = base_[r] + k * width;
        for (int i = 0; i < r; i++) x.p[i] = p[i];
        x.r = r;
        for (I j = q * step; j < min(width, (q + 1) * step); j++) {
          for (int t = 0; t < 5; t++) x.near[t] = near[j].near[t];
          body(x, i0 + j);
        }
        int i = 0; while (i + 1 < r && p[i] == p[i + 1]) i++;  // colexicographic successor
        if (r) { p[i]++; for (int j = 0; j < i; j++) p[j] = 0; }
      }
    }
  }
}
int main(int argc, char** argv) {
  if (argc < 10) return 1;
  N = atoi(argv[1]); w = atof(argv[2]); g = atof(argv[3]);
  T0 = atoi(argv[4]); int s1 = atoi(argv[5]), s2 = atoi(argv[6]); sf = atoi(argv[7]); Q = atoi(argv[8]);
  int iters = atoi(argv[9]);
  cost_[0] = cost_[3] = s2; cost_[1] = cost_[2] = s1; cost_[4] = 0;
  P = N - 5; if (P < 1) return 1;
  R = min(Q / sf, 38);
  if (Q / sf > 38 || T0 > 250) return 1;
  for (int n = 0; n < 128; n++) for (int k = 0; k < 40; k++) binom[n][k] = k == 0 ? 1 : n == 0 ? 0 : binom[n - 1][k - 1] + binom[n - 1][k];
  for (int k = 0; k < 1024; k++) root[k] = sqrt((double)k);
  cnt.assign(6, vector<I>(Q + 1, 1)); pre.assign(5, vector<vector<I>>(Q + 1));
  for (int k = 4; k >= 0; k--) for (int b = 0; b <= Q; b++) {
    I s = 0; pre[k][b].push_back(0);
    for (int v = 0; k == 4 ? v <= T0 : v * cost_[k] <= b; v++) { s += cnt[k + 1][b - v * cost_[k]]; pre[k][b].push_back(s); }
    cnt[k][b] = s;
  }
  I dim = 0;
  for (int r = 0; r <= R; r++) { base_.push_back(dim); dim += (r ? binom[P + r - 1][r] : 1) * cnt[0][Q - sf * r]; }
  // d bounds the floor from below on all configurations outside S: either n0 > T0, or the rest costs at
  // least Q + 1 and is paid at the cheapest price per unit of cost.  Among proved floors, take the one
  // that is highest there, with room at the top of the n0 ladder.
  double d = -1e300, best[4] = {0, 0, 0, 0}, off = -1e300;
  for (int is = 0; is < 20; is++) for (int iu = 0; iu < 10; iu++) for (int in = 0; in < 16; in++) {
    slope = w * is / 20; u_ = w * iu / 10; nstar = g * g / (w * w) + in * 0.5 * g / w; f0 = one_site(slope, u_, nstar);
    double price = min(slope / s1, min(w / s2, w / sf));
    double rest = f0 + price * (Q + 1), top = f0 + U(T0 + 1), score = min(rest, top - 1.5 * g * g / w);
    if (score > off) { off = score; d = min(rest, top); best[0] = f0; best[1] = slope; best[2] = u_; best[3] = nstar; }
  }
  f0 = best[0]; slope = best[1]; u_ = best[2]; nstar = best[3];
  double analytic = one_site(0, 0, 0);         // the floor's own bound, no large calculation
  F.resize(dim);
  vector<double> G(dim);
  each([&](const Conf& x, I i) {
    double lg = -0.5 * lgamma(x.near[4] + 1.0) + phonons(x) * log(g / w) - 1.2 * (x.near[1] + x.near[2]) - 1.8 * (x.near[0] + x.near[3]);
    for (int k = 0; k < x.r; k++) lg -= 2.4 + 0.5 * (min(x.p[k], P - 1 - x.p[k]));
    F[i] = exp(max(lg, -500.0));
  });
  double E = analytic;
  auto solve = [&](bool outside, int n) {
    for (int it = 0; it < n; it++) {
      double num = 0, den = 0, lo = 1e300, hi = -1e300;
      each([&](const Conf& x, I i) { double s = offdiag(x, i, outside, E); G[i] = s / (w * phonons(x) - E); });
#pragma omp parallel for reduction(+ : num, den) reduction(min : lo) reduction(max : hi)
      for (I i = 0; i < dim; i++) { num += G[i] * F[i]; den += F[i] * F[i]; double q = G[i] / F[i]; lo = min(lo, q); hi = max(hi, q); }
      double q = num / den; E += (1 - q) * 1.0;
      if (outside) E = min(E, d - 0.02);
#pragma omp parallel for
      for (I i = 0; i < dim; i++) F[i] = max(0.25 * F[i] + 0.75 * G[i] / q, 1e-290);
      if (it % 50 == 49) fprintf(stderr, "  %d E %.11f ratio %.3e %.3e\n", it + 1, E, lo - 1, hi - 1);
      if (hi - lo < 1e-11) break;
    }
  };
  solve(false, iters);
  long double num = 0, den = 0;
  each([&](const Conf& x, I i) { G[i] = F[i] * (w * phonons(x) * F[i] - offdiag(x, i, false, 0)); });
#pragma omp parallel for reduction(+ : num, den)
  for (I i = 0; i < dim; i++) { num += G[i]; den += (long double)F[i] * F[i]; }
  double upper = (double)(num / den) + 1e-10;  // allowance far above the rounding error, see README.md
  double lower = analytic;
  if (d > analytic + 1e-3) {
    solve(true, iters);
    // With the outside eliminated at energy T, every value min(T, local energy) is a lower bound.
    double T = min(upper, min(d - 0.01, E + 1e-9));
    each([&](const Conf& x, I i) {
      double s = offdiag(x, i, true, T) / F[i], v = w * phonons(x);
      G[i] = v - s - 1e-12 * (1 + v + s);
    });
    double low = T;
#pragma omp parallel for reduction(min : low)
    for (I i = 0; i < dim; i++) low = min(low, G[i]);
    fprintf(stderr, "  T %.8f certificate %.8f\n", T, low);
    lower = max(lower, low);
  }
  printf("N %d w %g g %.15g T0 %d costs %d %d %d Q %d dim %ld floor %.6f + %.4f r1 + %.4f far + %.4f (n0 - %.4f)+, outside %.4f, analytic %.6f\nlower %.10f upper %.10f gap %.3e\n",
         N, w, g, T0, s1, s2, sf, Q, (long)dim, f0, slope, w, u_, nstar, d, analytic, lower, upper, upper - lower);
}
