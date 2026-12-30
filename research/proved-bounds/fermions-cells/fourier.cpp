// Fast versions of the two linear maps between the kept Gram entries of a block and its real matrices at the momenta of a grid.
// They are used by the search only; proof.py forms the matrices of the proof on its own, in numpy.
//
// Entries with i <= j, sorted by (i, j): those of (i, j) are begin[i n + j] <= t < begin[i n + j + 1], each with a shift, the number of its
// representative and a sign. W(k), which makes the matrices real, has the entry alpha at row a and beta at row b of each column;
// alpha and beta: [column][k] real parts, then [column][k] imaginary parts.
#include <algorithm>
#include <cstdint>
#include <vector>
typedef int64_t i64;

extern "C" {

// out[k][c][d] = W(k)' G(k) W(k) with G(k)_ij = sum_r e^(ikr) sign v[gather]
void forward(int n, int K, const int64_t *begin, const uint16_t *S, const int32_t *gather, const int8_t *sign,
             const double *v, const double *pre, const double *pim, const int64_t *a, const int64_t *b,
             const double *alpha, const double *beta, double *out) {
  std::vector<double> G(size_t(n) * n * 2 * K, 0.0), sum(K);
  for (int i = 0; i < n; i++)
    for (int j = i; j < n; j++) {
      double *g = &G[(size_t(i) * n + j) * 2 * K], *h = &G[(size_t(j) * n + i) * 2 * K];
      for (i64 t = begin[size_t(i) * n + j]; t < begin[size_t(i) * n + j + 1]; t++) {
        double x = v[gather[t]] * sign[t];
        const double *p = pre + size_t(S[t]) * K, *q = pim + size_t(S[t]) * K;
        for (int k = 0; k < K; k++) g[k] += x * p[k];
        for (int k = 0; k < K; k++) g[K + k] += x * q[k];
      }
      if (i < j) for (int k = 0; k < K; k++) { h[k] = g[k]; h[K + k] = -g[K + k]; }
    }
  const size_t im = size_t(n) * K;
  for (int c = 0; c < n; c++)
    for (int d = c; d < n; d++) {
      std::fill(sum.begin(), sum.end(), 0.0);
      for (int s = 0; s < 4; s++) {
        int x = s & 1, y = s >> 1;
        if ((x && b[c] == a[c]) || (y && b[d] == a[d])) continue;
        const double *l = (x ? beta : alpha) + size_t(c) * K, *r = (y ? beta : alpha) + size_t(d) * K;
        const double *g = &G[(size_t(x ? b[c] : a[c]) * n + (y ? b[d] : a[d])) * 2 * K];
        for (int k = 0; k < K; k++) {
          double re = l[k] * r[k] + l[im + k] * r[im + k], ig = l[k] * r[im + k] - l[im + k] * r[k];     // conj(l) r
          sum[k] += re * g[k] - ig * g[K + k];
        }
      }
      for (int k = 0; k < K; k++) out[(size_t(k) * n + c) * n + d] = out[(size_t(k) * n + d) * n + c] = sum[k];
    }
}

// The adjoint, momenta weighted with star: res[gather] += sign sum_k star Re(e^(ikr) conj(W) X W^T)_ij over all (i, j).
void backward(int n, int K, const int64_t *begin, const uint16_t *S, const int32_t *gather, const int8_t *sign,
              const double *X, const double *pre, const double *pim, const int64_t *a, const int64_t *b,
              const double *alpha, const double *beta, const double *star, double *res) {
  std::vector<double> G(size_t(n) * n * 2 * K, 0.0), x(K);
  const size_t im = size_t(n) * K;
  for (int c = 0; c < n; c++)
    for (int d = 0; d < n; d++) {
      for (int k = 0; k < K; k++) x[k] = X[(size_t(k) * n + c) * n + d] * star[k];
      for (int s = 0; s < 4; s++) {
        int p = s & 1, q = s >> 1;
        if ((p && b[c] == a[c]) || (q && b[d] == a[d])) continue;
        i64 i = p ? b[c] : a[c], j = q ? b[d] : a[d];
        if (i > j) continue;
        const double *l = (p ? beta : alpha) + size_t(c) * K, *r = (q ? beta : alpha) + size_t(d) * K;
        double *g = &G[(size_t(i) * n + j) * 2 * K];
        for (int k = 0; k < K; k++) {
          double re = l[k] * r[k] + l[im + k] * r[im + k], ig = l[k] * r[im + k] - l[im + k] * r[k];
          g[k] += re * x[k];
          g[K + k] += ig * x[k];
        }
      }
    }
  for (int i = 0; i < n; i++)
    for (int j = i; j < n; j++) {
      const double *g = &G[(size_t(i) * n + j) * 2 * K];
      for (i64 t = begin[size_t(i) * n + j]; t < begin[size_t(i) * n + j + 1]; t++) {
        const double *p = pre + size_t(S[t]) * K, *q = pim + size_t(S[t]) * K;
        double sum = 0;
        for (int k = 0; k < K; k++) sum += g[k] * p[k] - g[K + k] * q[k];
        res[gather[t]] += (i < j ? 2 : 1) * sign[t] * sum;
      }
    }
}
}
