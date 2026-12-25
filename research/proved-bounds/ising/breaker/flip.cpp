// y_i = sum over the n sites of x at the configuration with that spin turned. Referee's own kernel for ed.py.
// Full space: N = 2^n, m = n.  Half space (top spin up, even vectors): N = 2^(n-1), m = n-1, and turning the top spin
// equals turning all the others, i -> N-1-i.
#include <cstddef>
extern "C" void flipsum(const double *x, double *y, int m, int half) {
  const size_t N = size_t(1) << m;
  if (half) for (size_t i = 0; i < N; i++) y[i] = x[N - 1 - i];
  else for (size_t i = 0; i < N; i++) y[i] = 0;
  const int low = m < 11 ? m : 11;
  for (size_t b = 0; b < N; b += size_t(1) << low)
    for (int j = 0; j < low; j++) {
      const size_t s = size_t(1) << j;
      for (size_t a = b; a < b + (size_t(1) << low); a += 2 * s)
        for (size_t i = a; i < a + s; i++) { const double p = x[i], q = x[i + s]; y[i] += q; y[i + s] += p; }
    }
  for (int j = low; j < m; j++) {
    const size_t s = size_t(1) << j;
    for (size_t a = 0; a < N; a += 2 * s)
      for (size_t i = a; i < a + s; i++) { const double p = x[i], q = x[i + s]; y[i] += q; y[i + s] += p; }
  }
}
// least d_i - h f_i / v_i, lowered by a bound on the rounding; -inf if some v_i is not a positive finite number
extern "C" double least(const double *d, const double *f, const double *v, double h, size_t N, int n, size_t *seen) {
  double low = 1e300; size_t c = 0;
  for (size_t i = 0; i < N; i++) {
    if (!(v[i] > 0 && v[i] < 1e300 && f[i] >= 0 && f[i] < 1e300)) return -1e300;
    const double t = h * f[i] / v[i], a = d[i] < 0 ? -d[i] : d[i];
    const double q = d[i] - t - (a + t) * (n + 10) * 2.3e-16;
    if (!(q > -1e300)) return -1e300;
    if (q < low) low = q;
    c++;
  }
  *seen = c;
  return low;
}
