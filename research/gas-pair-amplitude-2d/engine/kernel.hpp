#pragma once
#include <cstddef>
#include <algorithm>
#include <cstring>
// Two small matrix products, written for long rows. They hold most of the time of the local energy.
typedef double v8d __attribute__((vector_size(64)));
static inline v8d ld8(const double* p) {
  v8d x;
  std::memcpy(&x, p, 64);
  return x;
}
static inline double sum8(const v8d& x) { return x[0] + x[1] + x[2] + x[3] + x[4] + x[5] + x[6] + x[7]; }
#define UNROLL _Pragma("GCC unroll 8")
// C[i][j] += al sum_m A[i][m] B[j][m]
template <int I, int J>
static inline void gram_(size_t m0, size_t m1, const double* A, size_t la, const double* B, size_t lb, double* C, size_t lc, double al) {
  v8d s0[J], s1[J], s2[J], s3[J];
  UNROLL for (int j = 0; j < J; j++) s0[j] = s1[j] = s2[j] = s3[j] = v8d{};
  size_t m = m0;
  for (; m + 8 <= m1; m += 8) {
    v8d a0 = ld8(A + m), a1 = I > 1 ? ld8(A + la + m) : a0, a2 = I > 1 ? ld8(A + 2 * la + m) : a0, a3 = I > 1 ? ld8(A + 3 * la + m) : a0;
    UNROLL for (int j = 0; j < J; j++) {
      v8d b = ld8(B + j * lb + m);
      s0[j] += a0 * b;
      if (I > 1) {
        s1[j] += a1 * b;
        s2[j] += a2 * b;
        s3[j] += a3 * b;
      }
    }
  }
  for (int j = 0; j < J; j++) {
    double r[4] = {sum8(s0[j]), sum8(s1[j]), sum8(s2[j]), sum8(s3[j])};
    for (size_t k = m; k < m1; k++)
      for (int i = 0; i < I; i++) r[i] += A[i * la + k] * B[j * lb + k];
    for (int i = 0; i < I; i++) C[i * lc + j] += al * r[i];
  }
}
static void gram(int na, int nb, size_t M, const double* A, size_t la, const double* B, size_t lb, double* C, size_t lc, double al) {
  const size_t BL = 512;
  for (size_t m0 = 0; m0 < M; m0 += BL) {
    size_t m1 = std::min(M, m0 + BL);
    int i = 0;
    for (; i + 4 <= na; i += 4) {
      int j = 0;
      for (; j + 4 <= nb; j += 4) gram_<4, 4>(m0, m1, A + i * la, la, B + j * lb, lb, C + i * lc + j, lc, al);
      for (; j < nb; j++) gram_<4, 1>(m0, m1, A + i * la, la, B + j * lb, lb, C + i * lc + j, lc, al);
    }
    for (; i < na; i++) {
      int j = 0;
      for (; j + 4 <= nb; j += 4) gram_<1, 4>(m0, m1, A + i * la, la, B + j * lb, lb, C + i * lc + j, lc, al);
      for (; j < nb; j++) gram_<1, 1>(m0, m1, A + i * la, la, B + j * lb, lb, C + i * lc + j, lc, al);
    }
  }
}
// C[i][m] += al sum_l G[i][l] B[l][m]
template <int I, int K>
static inline void axpy_(size_t m0, size_t m1, const double* G, size_t lg, const double* B, size_t lb, double* C, size_t lc, double al) {
  v8d g0[K], g1[K], g2[K], g3[K];
  auto br = [](double x) { return v8d{x, x, x, x, x, x, x, x}; };
  for (int k = 0; k < K; k++) {
    g0[k] = br(al * G[k]);
    if (I > 1) {
      g1[k] = br(al * G[lg + k]);
      g2[k] = br(al * G[2 * lg + k]);
      g3[k] = br(al * G[3 * lg + k]);
    }
  }
  size_t m = m0;
  for (; m + 8 <= m1; m += 8) {
    v8d c0 = ld8(C + m), c1 = I > 1 ? ld8(C + lc + m) : c0, c2 = I > 1 ? ld8(C + 2 * lc + m) : c0, c3 = I > 1 ? ld8(C + 3 * lc + m) : c0;
    UNROLL for (int k = 0; k < K; k++) {
      v8d b = ld8(B + k * lb + m);
      c0 += g0[k] * b;
      if (I > 1) {
        c1 += g1[k] * b;
        c2 += g2[k] * b;
        c3 += g3[k] * b;
      }
    }
    std::memcpy(C + m, &c0, 64);
    if (I > 1) {
      std::memcpy(C + lc + m, &c1, 64);
      std::memcpy(C + 2 * lc + m, &c2, 64);
      std::memcpy(C + 3 * lc + m, &c3, 64);
    }
  }
  for (; m < m1; m++)
    for (int i = 0; i < I; i++) {
      double c = C[i * lc + m];
      for (int k = 0; k < K; k++) c += al * G[i * lg + k] * B[k * lb + m];
      C[i * lc + m] = c;
    }
}
static void axpys(int na, int nl, size_t M, const double* G, size_t lg, const double* B, size_t lb, double* C, size_t lc, double al) {
  const size_t BL = 512;
  for (size_t m0 = 0; m0 < M; m0 += BL) {
    size_t m1 = std::min(M, m0 + BL);
    int l = 0;
    for (; l + 4 <= nl; l += 4) {
      int i = 0;
      for (; i + 4 <= na; i += 4) axpy_<4, 4>(m0, m1, G + i * lg + l, lg, B + l * lb, lb, C + i * lc, lc, al);
      for (; i < na; i++) axpy_<1, 4>(m0, m1, G + i * lg + l, lg, B + l * lb, lb, C + i * lc, lc, al);
    }
    for (; l < nl; l++) {
      int i = 0;
      for (; i + 4 <= na; i += 4) axpy_<4, 1>(m0, m1, G + i * lg + l, lg, B + l * lb, lb, C + i * lc, lc, al);
      for (; i < na; i++) axpy_<1, 1>(m0, m1, G + i * lg + l, lg, B + l * lb, lb, C + i * lc, lc, al);
    }
  }
}
