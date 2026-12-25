// Changes of basis for solve.py: Hermitian matrices g(k), given by their upper triangle, against the real
// matrices W' g W, where the columns of W hold only a few entries (inversion and mirror symmetry).
#include <algorithm>
#include <cstdint>
#include <cstring>
#include <vector>
typedef int32_t i32;
typedef int64_t i64;
using std::vector;

namespace {
void transpose(int n, int m, const double *a, double *b) {
  for (int i0 = 0; i0 < n; i0 += 16)
    for (int j0 = 0; j0 < m; j0 += 16)
      for (int i = i0; i < std::min(n, i0 + 16); i++)
        for (int j = j0; j < std::min(m, j0 + 16); j++) b[size_t(j) * n + i] = a[size_t(i) * m + j];
}
inline void axpy(int n, double a, const double *x, double *y) {
  for (int i = 0; i < n; i++) y[i] += a * x[i];
}
}  // namespace

template <class Real>
void unfold(int N, int P, const i32 *pi, const i32 *pj, int nk, const Real *half, int zero, const double *lone, double corner,
            int jobs, const i32 *k, const i32 *size, const i64 *first, const i64 *ptr, const i32 *row, const double *val, double *out);
// half: rows cos(k), then sin(k) of the pairs (i <= j). Job t uses momentum k[t]; its W has size[t] columns,
// entries ptr[c]..ptr[c+1] for the columns c from first[t] on. out holds the real matrices one after another.
template <class Real>
void unfold(int N, int P, const i32 *pi, const i32 *pj, int nk, const Real *half, int zero, const double *lone, double corner,
            int jobs, const i32 *k, const i32 *size, const i64 *first, const i64 *ptr, const i32 *row, const double *val, double *out) {
  vector<double> gr(size_t(N) * N), gi(gr.size()), tr(gr.size()), ti(gr.size()), ur(gr.size()), ui(gr.size());
  int last = -1;
  for (int t = 0; t < jobs; t++) {
    if (k[t] != last) {
      last = k[t];
      std::fill(gr.begin(), gr.end(), 0.0);
      std::fill(gi.begin(), gi.end(), 0.0);
      const Real *c = half + size_t(last) * P, *s = half + size_t(nk + last) * P;
      for (int p = 0; p < P; p++) {
        size_t a = size_t(pi[p]) * N + pj[p], b = size_t(pj[p]) * N + pi[p];
        gi[b] = -s[p]; gi[a] = s[p];
        gr[a] = gr[b] = c[p];
      }
      if (lone && last == zero) {
        for (int j = 0; j < N - 1; j++) gr[size_t(N - 1) * N + j] = gr[size_t(j) * N + N - 1] = lone[j];
        gr[size_t(N) * N - 1] = corner;
      }
    }
    int n = size[t];
    const i64 *q = ptr + first[t];
    std::fill(tr.begin(), tr.begin() + size_t(n) * N, 0.0);      // rows b: (g W)[:, b], from g[i][j] = conj g[j][i]
    std::fill(ti.begin(), ti.begin() + size_t(n) * N, 0.0);
    for (int b = 0; b < n; b++)
      for (i64 e = q[b]; e < q[b + 1]; e++) {
        const double *xr = &gr[size_t(row[e]) * N], *xi = &gi[size_t(row[e]) * N];
        double *yr = &tr[size_t(b) * N], *yi = &ti[size_t(b) * N], a = val[2 * e], c = val[2 * e + 1];
        for (int i = 0; i < N; i++) { yr[i] += a * xr[i] + c * xi[i]; yi[i] += c * xr[i] - a * xi[i]; }
      }
    transpose(n, N, tr.data(), ur.data());
    transpose(n, N, ti.data(), ui.data());
    std::fill(out, out + size_t(n) * n, 0.0);
    for (int a = 0; a < n; a++)
      for (i64 e = q[a]; e < q[a + 1]; e++) {
        axpy(n, val[2 * e], &ur[size_t(row[e]) * n], out + size_t(a) * n);
        axpy(n, val[2 * e + 1], &ui[size_t(row[e]) * n], out + size_t(a) * n);
      }
    out += size_t(n) * n;
  }
}

// The adjoint: g(k) = sum of W X W' over the jobs of one momentum, times the weight of k, into `half`.
template <class Real>
void fold(int N, int P, const i32 *pi, const i32 *pj, int nk, Real *half, int zero, double *lone, const double *weight,
          int jobs, const i32 *k, const i32 *size, const i64 *first, const i64 *ptr, const i32 *row, const double *val, const double *in) {
  vector<double> gr(size_t(N) * N), gi(gr.size()), tr(gr.size()), ti(gr.size()), ur(gr.size()), ui(gr.size());
  for (int t = 0; t < jobs; t++) {
    if (!t || k[t] != k[t - 1]) {
      std::fill(gr.begin(), gr.end(), 0.0);
      std::fill(gi.begin(), gi.end(), 0.0);
    }
    int n = size[t];
    const i64 *q = ptr + first[t];
    std::fill(tr.begin(), tr.begin() + size_t(n) * N, 0.0);      // W X, rows i
    std::fill(ti.begin(), ti.begin() + size_t(n) * N, 0.0);
    for (int a = 0; a < n; a++)
      for (i64 e = q[a]; e < q[a + 1]; e++) {
        axpy(n, val[2 * e], in + size_t(a) * n, &tr[size_t(row[e]) * n]);
        axpy(n, val[2 * e + 1], in + size_t(a) * n, &ti[size_t(row[e]) * n]);
      }
    transpose(N, n, tr.data(), ur.data());                       // rows b
    transpose(N, n, ti.data(), ui.data());
    for (int b = 0; b < n; b++)
      for (i64 e = q[b]; e < q[b + 1]; e++) {                    // g[i][j] += (W X)[i][b] conj W[j][b], stored as g[j][i]
        double a = val[2 * e], c = val[2 * e + 1], *yr = &gr[size_t(row[e]) * N], *yi = &gi[size_t(row[e]) * N];
        const double *xr = &ur[size_t(b) * N], *xi = &ui[size_t(b) * N];
        for (int i = 0; i < N; i++) { yr[i] += a * xr[i] + c * xi[i]; yi[i] += a * xi[i] - c * xr[i]; }
      }
    in += size_t(n) * n;
    if (t + 1 == jobs || k[t + 1] != k[t]) {
      Real *c = half + size_t(k[t]) * P, *s = half + size_t(nk + k[t]) * P;
      for (int p = 0; p < P; p++) {
        size_t a = size_t(pj[p]) * N + pi[p];
        c[p] = weight[k[t]] * gr[a];
        s[p] = weight[k[t]] * gi[a];
      }
      if (lone && k[t] == zero) for (int j = 0; j < N; j++) lone[j] = gr[size_t(N - 1) * N + j];
    }
  }
}

extern "C" {
#define ARGS_OUT int N, int P, const i32 *pi, const i32 *pj, int nk
#define ARGS_IN int jobs, const i32 *k, const i32 *size, const i64 *first, const i64 *ptr, const i32 *row, const double *val
void unfold_single(ARGS_OUT, const float *half, int zero, const double *lone, double corner, ARGS_IN, double *out) {
  unfold(N, P, pi, pj, nk, half, zero, lone, corner, jobs, k, size, first, ptr, row, val, out);
}
void unfold_double(ARGS_OUT, const double *half, int zero, const double *lone, double corner, ARGS_IN, double *out) {
  unfold(N, P, pi, pj, nk, half, zero, lone, corner, jobs, k, size, first, ptr, row, val, out);
}
void fold_single(ARGS_OUT, float *half, int zero, double *lone, const double *weight, ARGS_IN, const double *in) {
  fold(N, P, pi, pj, nk, half, zero, lone, weight, jobs, k, size, first, ptr, row, val, in);
}
void fold_double(ARGS_OUT, double *half, int zero, double *lone, const double *weight, ARGS_IN, const double *in) {
  fold(N, P, pi, pj, nk, half, zero, lone, weight, jobs, k, size, first, ptr, row, val, in);
}

// table[at] = z[member] sign, and the reverse: z[member] += table[at] sign times
void scatter_single(i64 n, const i64 *at, const i32 *member, const double *sign, const double *z, float *table) {
  for (i64 e = 0; e < n; e++) table[at[e]] = float(z[member[e]] * sign[e]);
}
void scatter_double(i64 n, const i64 *at, const i32 *member, const double *sign, const double *z, double *table) {
  for (i64 e = 0; e < n; e++) table[at[e]] = z[member[e]] * sign[e];
}
void collect_single(i64 n, const i64 *at, const i32 *member, const double *sign, double *z, const float *table) {
  for (i64 e = 0; e < n; e++) z[member[e]] += table[at[e]] * sign[e];
}
void collect_double(i64 n, const i64 *at, const i32 *member, const double *sign, double *z, const double *table) {
  for (i64 e = 0; e < n; e++) z[member[e]] += table[at[e]] * sign[e];
}
}
