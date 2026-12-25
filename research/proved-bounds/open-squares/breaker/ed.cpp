// Lowest energy of H = sum_b J_b S_a.S_b (spin 1/2, any n <= 26) by Lanczos in the sector with floor(n/2) spins up.
// Independent of ../exact.cpp: states are ranked by a two-table (Lin) lookup, H is applied through spin exchange,
// S_a.S_b = P_ab / 2 - 1 / 4 with P_ab the swap of the two spins. Selects convergence on the lowest Ritz value.
#include <cmath>
#include <cstdint>
#include <vector>
#include <algorithm>
typedef std::vector<double> V;
static double tri_low(const V &a, const V &b, int m) {            // least eigenvalue of a tridiagonal matrix, by bisection
  double lo = 1e300, hi = 1e300;
  for (int i = 0; i < m; i++) {
    double r = (i ? std::fabs(b[i - 1]) : 0) + (i < m - 1 ? std::fabs(b[i]) : 0);
    lo = std::min(lo, a[i] - r); hi = std::min(hi, a[i]);
  }
  hi += 1e-9;
  for (int k = 0; k < 200 && hi - lo > 1e-14 * (1 + std::fabs(lo)); k++) {
    double x = (lo + hi) / 2, d = a[0] - x; int neg = d < 0;
    for (int i = 1; i < m; i++) { if (d == 0) d = 1e-300; d = a[i] - x - b[i - 1] * b[i - 1] / d; neg += d < 0; }
    if (neg >= 1) hi = x; else lo = x;
  }
  return (lo + hi) / 2;
}
extern "C" double ground(int n, int nb, const int *A, const int *B, const double *J, int most, double tol, int up) {
  const int h = n / 2;
  const uint32_t low = (1u << h) - 1;
  std::vector<uint32_t> basis;
  std::vector<int64_t> base(size_t(1) << (n - h), -1);
  std::vector<int32_t> rank(size_t(1) << h);
  std::vector<int> c(h + 1, 0);
  for (uint32_t s = 0; s <= low; s++) rank[s] = c[__builtin_popcount(s)]++;
  std::vector<std::vector<uint32_t>> by(h + 1);
  for (uint32_t s = 0; s <= low; s++) by[__builtin_popcount(s)].push_back(s);
  for (uint32_t t = 0; t < (1u << (n - h)); t++) {
    int need = up - __builtin_popcount(t);
    if (need < 0 || need > h) continue;
    base[t] = basis.size();
    for (uint32_t s : by[need]) basis.push_back(t << h | s);
  }
  const int64_t N = basis.size();
  double shift = 0;
  for (int k = 0; k < nb; k++) shift -= J[k] / 4;
  V v(N), u(N, 0.0), w(N), al, be;
  uint64_t x = 88172645463325252ull;
  double nn = 0;
  for (auto &y : v) { x ^= x << 13; x ^= x >> 7; x ^= x << 17; y = double(x >> 11) / 9007199254740992.0 - 0.5; nn += y * y; }
  for (auto &y : v) y /= std::sqrt(nn);
  double off = 0, last = 1e300;
  for (int m = 0; m < std::min<int64_t>(most, N); m++) {
    double e = 0;
    for (int64_t i = 0; i < N; i++) {
      uint32_t s = basis[i];
      double t = 0;
      for (int k = 0; k < nb; k++) {
        uint32_t d = ((s >> A[k]) ^ (s >> B[k])) & 1u;
        uint32_t q = s ^ (d << A[k]) ^ (d << B[k]);
        t += J[k] * v[d ? base[q >> h] + rank[q & low] : i];
      }
      w[i] = t / 2 - off * u[i];
      e += w[i] * v[i];
    }
    double r = 0;
    for (int64_t i = 0; i < N; i++) { w[i] -= e * v[i]; r += w[i] * w[i]; }
    off = std::sqrt(r);
    al.push_back(e); be.push_back(off);
    if (m % 5 == 4 || off < 1e-9) {
      double now = tri_low(al, be, m + 1);
      if (std::fabs(now - last) < tol || off < 1e-9) return now + shift;
      last = now;
    }
    for (int64_t i = 0; i < N; i++) { u[i] = v[i]; v[i] = w[i] / off; }
  }
  return tri_low(al, be, al.size()) + shift;
}
