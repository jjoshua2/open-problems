// Lowest energy of H = sum J_ij S_i.S_j (spin 1/2, up to 26 sites) in the sector S^z = 0, by Lanczos.
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <random>
#include <vector>
using std::vector;

extern "C" double lowest(int n, int nb, const int32_t *a, const int32_t *b, const double *J, int steps, double *alpha, double *beta) {
  int h = n / 2, up = n / 2;
  uint32_t low = (1u << h) - 1;
  vector<uint32_t> state;
  vector<int64_t> offset(1u << (n - h)), place(1u << h);
  vector<int> count(h + 1, 0);
  for (uint32_t s = 0; s < (1u << h); s++) place[s] = count[__builtin_popcount(s)]++;
  for (uint32_t t = 0; t < (1u << (n - h)); t++) {
    offset[t] = state.size();
    int need = up - __builtin_popcount(t);
    if (need >= 0 && need <= h)
      for (uint32_t s = 0; s < (1u << h); s++) if (__builtin_popcount(s) == need) state.push_back(t << h | s);
  }
  int64_t N = state.size();
  vector<double> v(N), w(N), u(N, 0.0);
  std::mt19937 gen(1);
  std::normal_distribution<double> normal;
  double norm = 0;
  for (auto &x : v) { x = normal(gen); norm += x * x; }
  for (auto &x : v) x /= std::sqrt(norm);
  double off = 0;
  int m = 0;
  for (; m < steps; m++) {
    for (int64_t i = 0; i < N; i++) {
      uint32_t s = state[i];
      double d = 0, sum = 0;
      for (int k = 0; k < nb; k++) {
        uint32_t mask = (1u << a[k]) | (1u << b[k]), x = s & mask;
        if (x == 0 || x == mask) d += J[k] / 4;
        else { d -= J[k] / 4; uint32_t t = s ^ mask; sum += J[k] / 2 * v[offset[t >> h] + place[t & low]]; }
      }
      w[i] = d * v[i] + sum - off * u[i];
    }
    double e = 0;
    for (int64_t i = 0; i < N; i++) e += w[i] * v[i];
    double r = 0;
    for (int64_t i = 0; i < N; i++) { w[i] -= e * v[i]; r += w[i] * w[i]; }
    alpha[m] = e; beta[m] = off = std::sqrt(r);
    if (off < 1e-10) { m++; break; }
    for (int64_t i = 0; i < N; i++) { u[i] = v[i]; v[i] = w[i] / off; }
  }
  return m;
}
