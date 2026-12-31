// Splits symmetric matrices into positive and negative parts, one matrix per core.
// LAPACK and BLAS come in as function pointers from scipy.
#include <algorithm>
#include <cstdint>
#include <vector>
typedef void (*Syevd)(char *, char *, int *, double *, int *, double *, double *, int *, int *, int *, int *);
typedef void (*Gemm)(char *, char *, int *, int *, int *, double *, double *, int *, double *, int *, double *, double *, int *);

extern "C" void split(int count, const int32_t *size, const int64_t *start, double *x, double *pos, void *syevd, void *gemm) {
#pragma omp parallel for schedule(dynamic, 1) num_threads(1)
  for (int m = 0; m < count; m++) {
    int n = size[m], info, lw = 1 + 6 * n + 2 * n * n, li = 3 + 5 * n;
    double *a = x + start[m], *p = pos + start[m];
    std::vector<double> v(a, a + size_t(n) * n), w(n), work(lw), s(size_t(n) * n);
    std::vector<int> iwork(li);
    char job = 'V', lo = 'L', no = 'N', tr = 'T';
    (*reinterpret_cast<Syevd>(syevd))(&job, &lo, &n, v.data(), &n, w.data(), work.data(), &lw, iwork.data(), &li, &info);
    int neg = std::lower_bound(w.begin(), w.end(), 0.0) - w.begin();
    bool top = n - neg <= neg;  // build the part with fewer eigenvalues
    int from = top ? neg : 0, k = top ? n - neg : neg;
    double one = 1, zero = 0;
    std::fill(p, p + size_t(n) * n, 0.0);
    if (k) {
      for (int j = 0; j < k; j++)
        for (int i = 0; i < n; i++) s[size_t(j) * n + i] = v[size_t(from + j) * n + i] * w[from + j];
      (*reinterpret_cast<Gemm>(gemm))(&no, &tr, &n, &n, &k, &one, s.data(), &n, v.data() + size_t(from) * n, &n, &zero, p, &n);
    }
    if (!top) for (size_t i = 0; i < size_t(n) * n; i++) p[i] = a[i] - p[i];
  }
}
