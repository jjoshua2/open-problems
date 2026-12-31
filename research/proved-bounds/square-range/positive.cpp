// Positive parts of symmetric matrices, in double precision or (faster, good enough for the search) single precision.
// LAPACK and BLAS come in as function pointers from scipy.
#include <algorithm>
#include <cstdint>
#include <vector>

template <class Real>
void split(int count, const int32_t *size, const int64_t *start, const double *x, double *pos, void *syevd, void *gemm) {
  typedef void (*Syevd)(char *, char *, int *, Real *, int *, Real *, Real *, int *, int *, int *, int *);
  typedef void (*Gemm)(char *, char *, int *, int *, int *, Real *, Real *, int *, Real *, int *, Real *, Real *, int *);
  std::vector<Real> v, w, work, s, out;
  std::vector<int> iwork;
  for (int m = 0; m < count; m++) {
    int n = size[m], info, lw = 1 + 6 * n + 2 * n * n, li = 3 + 5 * n;
    const double *a = x + start[m];
    double *p = pos + start[m];
    size_t nn = size_t(n) * n;
    v.assign(a, a + nn); w.resize(n); work.resize(lw); s.resize(nn); out.assign(nn, 0); iwork.resize(li);
    char job = 'V', lo = 'L', no = 'N', tr = 'T';
    (*reinterpret_cast<Syevd>(syevd))(&job, &lo, &n, v.data(), &n, w.data(), work.data(), &lw, iwork.data(), &li, &info);
    int neg = std::lower_bound(w.begin(), w.begin() + n, Real(0)) - w.begin();
    bool top = n - neg <= neg;  // build the part with fewer eigenvalues
    int from = top ? neg : 0, k = top ? n - neg : neg;
    Real one = 1, zero = 0;
    if (k) {
      for (int j = 0; j < k; j++)
        for (int i = 0; i < n; i++) s[size_t(j) * n + i] = v[size_t(from + j) * n + i] * w[from + j];
      (*reinterpret_cast<Gemm>(gemm))(&no, &tr, &n, &n, &k, &one, s.data(), &n, v.data() + size_t(from) * n, &n, &zero, out.data(), &n);
    }
    for (size_t i = 0; i < nn; i++) p[i] = top ? double(out[i]) : a[i] - double(out[i]);
  }
}

extern "C" {
void split_double(int c, const int32_t *n, const int64_t *at, const double *x, double *pos, void *e, void *g) { split<double>(c, n, at, x, pos, e, g); }
void split_single(int c, const int32_t *n, const int64_t *at, const double *x, double *pos, void *e, void *g) { split<float>(c, n, at, x, pos, e, g); }
}
