#pragma once
#include <immintrin.h>
#include <cmath>
#include <algorithm>
// log|det| and sign of a matrix by blocked elimination with row pivoting, for values only: a third of the work of the inverse and in blocks.
// a: rows of length ld (a multiple of 8, padded)
static double log_det(double *a, int n, int ld, double &sign) {
  const int NB = 24;
  double l = 0;
  for (int s = 0; s < n; s += NB) {
    const int e = std::min(n, s + NB);
    for (int c = s; c < e; c++) {
      int p = c;
      double m = std::fabs(a[c * ld + c]);
      for (int r = c + 1; r < n; r++) {
        double v = std::fabs(a[r * ld + c]);
        if (v > m) m = v, p = r;
      }
      if (p != c) std::swap_ranges(a + p * ld, a + p * ld + n, a + c * ld), sign = -sign;
      const double d = a[c * ld + c], *u = a + c * ld;
      if (d < 0) sign = -sign;
      l += std::log(std::fabs(d));
      const double q = 1 / d;
      for (int r = c + 1; r < n; r++) {
        double *w = a + r * ld, f = w[c] * q;
        w[c] = f;
#pragma GCC ivdep
        for (int j = c + 1; j < e; j++) w[j] -= f * u[j];
      }
    }
    if (e == n) break;
    for (int r = s + 1; r < e; r++) // rows of the block: the unit lower triangle
      for (int k = s; k < r; k++) {
        const double f = a[r * ld + k], *u = a + k * ld;
        double *w = a + r * ld;
#pragma GCC ivdep
        for (int j = e; j < n; j++) w[j] -= f * u[j];
      }
    const int nb = e - s;
    auto kernel = [&](int r, int j, auto rows) {
      constexpr int R = decltype(rows)::value;
      __m512d c0[R], c1[R];
      for (int i = 0; i < R; i++) c0[i] = _mm512_loadu_pd(a + (r + i) * ld + j), c1[i] = _mm512_loadu_pd(a + (r + i) * ld + j + 8);
      for (int k = 0; k < nb; k++) {
        const double *u = a + (s + k) * ld + j;
        __m512d u0 = _mm512_loadu_pd(u), u1 = _mm512_loadu_pd(u + 8);
#pragma GCC unroll 12
        for (int i = 0; i < R; i++) {
          __m512d f = _mm512_set1_pd(a[(r + i) * ld + s + k]);
          c0[i] = _mm512_fnmadd_pd(f, u0, c0[i]), c1[i] = _mm512_fnmadd_pd(f, u1, c1[i]);
        }
      }
      for (int i = 0; i < R; i++) _mm512_storeu_pd(a + (r + i) * ld + j, c0[i]), _mm512_storeu_pd(a + (r + i) * ld + j + 8, c1[i]);
    };
    // columns e..n in steps of 16; the last step may run into the padding (ld >= n + 16)
    for (int j = e; j < n; j += 16) {
      int r = e;
      for (; r + 8 <= n; r += 8) kernel(r, j, std::integral_constant<int, 8>());
      for (; r < n; r++) kernel(r, j, std::integral_constant<int, 1>());
    }
  }
  return l;
}
