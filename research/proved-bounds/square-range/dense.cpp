// Cholesky test of M(k) = sum over rho of C_rho cos(k rho) + S_rho sin(k rho) on a fine grid of momenta.
// The caller sorts the entries (a >= b) by the coset of rho (0 or 1/2 in each direction) and by parity.
#include <cmath>
#include <cstdint>
#include <vector>
typedef int32_t i32;
typedef int64_t i64;
typedef void (*Potrf)(char *, int *, double *, int *, int *);
typedef void (*Gemm)(char *, char *, int *, int *, int *, double *, double *, int *, double *, int *, double *, double *, int *);

extern "C" {
// groups g: entries first[g]..first[g+1] with offsets hx[g], hy[g] (halves) and kind[g] = 0 cosine, 1 sine.
// coef: for each entry a (2R+1) x (2R+1) table in x, y. Rows: points (a, b), 0 <= b <= a, of the N x N grid with a in [from, to).
// Returns the number of points whose matrix minus shift is not positive; *seen counts all points.
i64 dense(int n, int R, int groups, const i64 *first, const i32 *hx, const i32 *hy, const i32 *kind, const i32 *row, const i32 *col,
          const double *coef, const double *shift, int N, int from, int to, i64 *seen, void *potrf_, void *gemm_) {
  Potrf potrf = reinterpret_cast<Potrf>(potrf_);
  Gemm gemm = reinterpret_cast<Gemm>(gemm_);
  const int w = 2 * R + 1;
  const i64 E = first[groups];
  const double unit = 2 * M_PI / N;
  std::vector<double> half(size_t(E) * w * 2), line, wave, m(size_t(n) * n), value;
  i64 bad = 0;
  *seen = 0;
  char tr = 'T', no = 'N', lo = 'L';
  double one = 1, zero = 0;
  for (int b = 0; b < to; b++) {              // k_y = b
    int a0 = from > b ? from : b, count = to - a0;
    if (count <= 0) continue;
    // sum over y first: for every entry and x the cosine and the sine part
    for (int g = 0; g < groups; g++) {
      double c[64], s[64];
      for (int y = 0; y < w; y++) {
        i64 t = (i64(2 * (y - R) + hy[g]) * b) % (2 * i64(N));
        c[y] = std::cos(unit * 0.5 * t); s[y] = std::sin(unit * 0.5 * t);
      }
      for (i64 e = first[g]; e < first[g + 1]; e++) {
        const double *q = coef + size_t(e) * w * w;
        double *hc = &half[size_t(e) * 2 * w];
        for (int x = 0; x < w; x++) {
          double u = 0, v = 0;
          for (int y = 0; y < w; y++) { u += q[x * w + y] * c[y]; v += q[x * w + y] * s[y]; }
          hc[x] = u; hc[w + x] = v;
        }
      }
    }
    // then over x for the whole line of k_x: cos(x+y) = cc - ss, sin(x+y) = sc + cs
    line.resize(size_t(E) * count);
    for (int g = 0; g < groups; g++) {
      int size = int(first[g + 1] - first[g]), inner = 2 * w;
      if (!size) continue;
      wave.resize(size_t(count) * inner);
      for (int i = 0; i < count; i++)
        for (int x = 0; x < w; x++) {
          i64 t = (i64(2 * (x - R) + hx[g]) * (a0 + i)) % (2 * i64(N));
          double c = std::cos(unit * 0.5 * t), s = std::sin(unit * 0.5 * t);
          wave[size_t(i) * inner + x] = kind[g] ? s : c;
          wave[size_t(i) * inner + w + x] = kind[g] ? c : -s;
        }
      value.resize(size_t(size) * count);
      gemm(&tr, &no, &count, &size, &inner, &one, wave.data(), &inner, &half[size_t(first[g]) * inner], &inner, &zero, value.data(), &count);
      for (int e = 0; e < size; e++)
        for (int i = 0; i < count; i++) line[size_t(i) * E + first[g] + e] = value[size_t(e) * count + i];
    }
    for (int i = 0; i < count; i++) {
      const double *v = &line[size_t(i) * E];
      for (i64 e = 0; e < E; e++) m[size_t(col[e]) * n + row[e]] = v[e];      // lower triangle, column-major
      for (int j = 0; j < n; j++) m[size_t(j) * n + j] -= shift[j];
      int info;
      potrf(&lo, &n, m.data(), &n, &info);
      bad += info != 0;
      ++*seen;
    }
  }
  return bad;
}
}
