// Products of 2 x 2 rotations on pairs of rows, applied to both sides of a symmetric matrix.  Library for paths.py.
#include <cstdint>
#include <vector>
#include <algorithm>
typedef int64_t I;
// out = (D A)^T for the n x n matrix A (rows contiguous).  D is the product of nw steps; step w mixes the row pairs
// i[2 e], i[2 e + 1] for first[w] <= e < first[w + 1] with the matrix m[4 e ..]:  (x, y) -> (m0 x + m1 y, m2 x + m3 y).
template <class T> static void half(const T* A, T* out, I n, I nw, const I* first, const int32_t* i, const T* m) {
  const I B = 64; std::vector<T> buf(n * B);
  for (I a = 0; a < n; a += B) {
    I b = std::min(B, n - a); T* x = buf.data();
    for (I r = 0; r < n; r++) for (I c = 0; c < b; c++) x[r * B + c] = A[r * n + a + c];
    for (I e = first[0]; e < first[nw]; e++) {
      T* __restrict__ p = x + i[2 * e] * B; T* __restrict__ q = x + i[2 * e + 1] * B; const T* s = m + 4 * e;
      if (p == q) { for (I c = 0; c < b; c++) p[c] *= s[0]; continue; }
      const T s0 = s[0], s1 = s[1], s2 = s[2], s3 = s[3];
      for (I c = 0; c < b; c++) { T u = p[c], v = q[c]; p[c] = s0 * u + s1 * v; q[c] = s2 * u + s3 * v; }
    }
    for (I r0 = 0; r0 < n; r0 += 16) for (I c = 0; c < b; c++) for (I r = r0; r < std::min(n, r0 + 16); r++) out[(a + c) * n + r] = x[r * B + c];
  }
}
extern "C" {
void both32(const float* A, float* out, float* tmp, I n, I nw, const I* first, const int32_t* i, const float* m) { half(A, tmp, n, nw, first, i, m); half(tmp, out, n, nw, first, i, m); }
void both64(const double* A, double* out, double* tmp, I n, I nw, const I* first, const int32_t* i, const double* m) { half(A, tmp, n, nw, first, i, m); half(tmp, out, n, nw, first, i, m); }
}
