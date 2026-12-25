// y = H x for H = -sum ZZ - h sum X in the X basis, even number of l: index = the lowest n-1 sites, the last site follows from the parity.
// Every bond turns two sites (-1), the field is diagonal: -h (n - 2 number of l).
#include <cstddef>
#include <cstdint>
extern "C" void apply(int n, int nb, const uint32_t *a, const uint32_t *b, double h, const double *x, double *y) {
  const uint32_t N = uint32_t(1) << (n - 1), top = N;
  for (uint32_t i = 0; i < N; i++) { int c = __builtin_popcount(i); c += c & 1; y[i] = -h * (n - 2 * c) * x[i]; }
  for (int k = 0; k < nb; k++) {
    const uint32_t m = ((uint32_t(1) << a[k]) | (uint32_t(1) << b[k])) & (top - 1);
    for (uint32_t i = 0; i < N; i++) y[i] -= x[i ^ m];
  }
}
