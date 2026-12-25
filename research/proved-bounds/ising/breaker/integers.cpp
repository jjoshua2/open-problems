// Exact check in whole numbers of (H v)_i >= m v_i for every configuration i, v_i positive whole numbers, H = -sum ZZ - h sum X.
// h = h20 / 20, m = M / 10^9:  (d_i 10^9 - M) v_i 20 >= h20 10^9 f_i, f_i = sum of v over the n single flips. Half space, top spin up (v even).
#include <cstdint>
#include <cstddef>
extern "C" long long violations(const int64_t *v, int n, int nb, const uint32_t *a, const uint32_t *b, int64_t h20, int64_t M, int64_t *seen, int64_t *smallest) {
  const uint32_t N = uint32_t(1) << (n - 1);
  long long bad = 0; int64_t c = 0, low = INT64_MAX;
  for (uint32_t i = 0; i < N; i++) {
    if (v[i] < low) low = v[i];
    if (v[i] <= 0) { bad++; continue; }
    __int128 f = v[N - 1 - i];
    for (int j = 0; j < n - 1; j++) f += v[i ^ (uint32_t(1) << j)];
    int64_t d = 0;
    for (int k = 0; k < nb; k++) d += ((i >> a[k] ^ i >> b[k]) & 1) ? 1 : -1;
    if (((__int128)d * 1000000000 - M) * v[i] * 20 < (__int128)h20 * 1000000000 * f) bad++;
    c++;
  }
  *seen = c; *smallest = low;
  return bad;
}
