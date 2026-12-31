// Lower bound on the lowest energy of H = -sum Z Z - h sum X on W x P sites (each direction open or a ring, up to 26 sites).
//   usage: exact W P openW openP h...
// The off-diagonal elements of H are <= 0. For any vector v with positive entries E0 >= min_i (H v)_i / v_i,
// because the ground state f can be taken >= 0 and 0 <= (f, (H - m) v) = (E0 - m)(f, v).
// v comes from Lanczos and a few sweeps v_i <- h sum_j v_j / (d_i - E); only the last loop is part of the proof.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <vector>
using namespace std;
typedef vector<double> V;
int n; size_t H; vector<float> d; double h;
static void flips(const V &v, V &w) {                    // w_i = sum over single flips; the last spin is kept up by the flip of all spins
  for (size_t i = 0; i < H; i++) w[i] = v[H - 1 - i];
  const size_t B = size_t(1) << 12;                      // low bits inside blocks that fit into the cache
  int low = min(n - 1, 12);
  for (size_t b = 0; b < H; b += B) for (int j = 0; j < low; j++) { size_t s = size_t(1) << j, e = min(H, b + B);
    for (size_t a = b; a < e; a += 2 * s) for (size_t i = a; i < a + s; i++) { w[i] += v[i + s]; w[i + s] += v[i]; } }
  for (int j = low; j < n - 1; j++) { size_t s = size_t(1) << j; for (size_t a = 0; a < H; a += 2 * s) for (size_t i = a; i < a + s; i++) { w[i] += v[i + s]; w[i + s] += v[i]; } }
}
static double dot(const V &a, const V &b) { double s = 0; for (size_t i = 0; i < H; i++) s += a[i] * b[i]; return s; }
int main(int c, char **a) {
  int W = atoi(a[1]), P = atoi(a[2]), ow = atoi(a[3]), op = atoi(a[4]); n = W * P; H = size_t(1) << (n - 1);
  vector<pair<int, int>> b;
  auto s = [&](int x, int y) { return x * P + y; };
  for (int x = 0; x < W; x++) for (int y = 0; y < P; y++) {
    if (x + 1 < W || (!ow && W > 2)) b.push_back({s(x, y), s((x + 1) % W, y)});
    if (y + 1 < P || (!op && P > 2)) b.push_back({s(x, y), s(x, (y + 1) % P)});
  }
  d.resize(H);
  for (size_t i = 0; i < H; i++) { int e = 0; for (auto &q : b) e += ((i >> q.first) ^ (i >> q.second)) & 1; d[i] = 2 * e - int(b.size()); }
  V v(H), w(H), f(H), old(H), sum(H);
  for (int k = 5; k < c; k++) {
    h = atof(a[k]);
    auto start = [&]() { for (size_t i = 0; i < H; i++) v[i] = exp(-0.55 / h * (d[i] + double(b.size()))); double t = 1 / sqrt(dot(v, v)); for (auto &x : v) x *= t; };
    vector<double> al, be, y;
    double E = 0;
    for (int pass = 0; pass < 2; pass++) {
      start(); fill(old.begin(), old.end(), 0.0); fill(sum.begin(), sum.end(), 0.0);
      double last = 0, prev = 0; int calm = 0, steps = pass ? int(al.size()) : 120;
      for (int it = 0; it < steps; it++) {
        if (pass) for (size_t i = 0; i < H; i++) sum[i] += y[it] * v[i];
        if (pass && it + 1 == steps) break;
        flips(v, f);
        double A = 0, N = 0;
        for (size_t i = 0; i < H; i++) { w[i] = d[i] * v[i] - h * f[i] - prev * old[i]; A += w[i] * v[i]; }
        for (size_t i = 0; i < H; i++) { w[i] -= A * v[i]; N += w[i] * w[i]; }
        N = sqrt(N);
        if (!pass) {
          al.push_back(A); be.push_back(N);
          int m = al.size(); double lo = -double(b.size()) - h * n - 1, hi = al[0];
          for (int r = 0; r < 100; r++) { double x = (lo + hi) / 2, q = 1; bool neg = false; for (int i = 0; i < m; i++) { q = al[i] - x - (i ? be[i - 1] * be[i - 1] / q : 0); if (q < 0) { neg = true; break; } } if (neg) hi = x; else lo = x; }
          E = lo;
          if (it > 5 && fabs(E - last) < 1e-14 * fabs(E) ? ++calm >= 6 : false) {          // lowest vector of the tridiagonal matrix by inverse iteration
            double x = E - 1e-11 * fabs(E); y.assign(m, 1); vector<double> q(m);
            for (int r = 0; r < 4; r++) {
              q[0] = al[0] - x; for (int i = 1; i < m; i++) { double l = be[i - 1] / q[i - 1]; q[i] = al[i] - x - l * be[i - 1]; y[i] -= l * y[i - 1]; }
              y[m - 1] /= q[m - 1]; for (int i = m - 2; i >= 0; i--) y[i] = (y[i] - be[i] * y[i + 1]) / q[i];
              double t = 0; for (double z : y) t += z * z; t = 1 / sqrt(t); for (double &z : y) z *= t;
            }
            break;
          }
          last = E;
        }
        prev = N;
        for (size_t i = 0; i < H; i++) { old[i] = v[i]; v[i] = w[i] / N; }
      }
    }
    v.swap(sum);
    double best = -1e300; int sweep = 0;
    for (; sweep < 12; sweep++) {
      flips(v, f);
      double low = 1e300; bool good = true;
      for (size_t i = 0; i < H; i++) {
        if (!(v[i] > 0)) { good = false; break; }
        double t = h * f[i] / v[i], r = d[i] - t - (n + 8) * 0x1p-52 * (fabs(d[i]) + t);     // every rounding error is far below the last term
        if (!(r == r)) { good = false; break; }                                              // not a number: the sweep does not count
        low = min(low, r);
      }
      if (good) best = max(best, low);
      if (good && E - low < 1e-7 * n) break;
      for (size_t i = 0; i < H; i++) v[i] = h * max(f[i], 1e-300) / (d[i] - E);
    }
    printf("%d %d %d %d %s %.9f %.11f %zu %d\n", W, P, ow, op, a[k], floor(best * 1e9) / 1e9, E, al.size(), sweep); fflush(stdout);
  }
}
