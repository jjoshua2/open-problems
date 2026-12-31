// Splits symmetric matrices into positive and negative parts, one matrix per core.
// LAPACK and BLAS come in as function pointers from scipy. The search may use single precision, which is twice as fast.
#include <algorithm>
#include <cstdint>
#include <vector>
template <class T> using Syevd = void (*)(char *, char *, int *, T *, int *, T *, T *, int *, int *, int *, int *);
template <class T> using Gemm = void (*)(char *, char *, int *, int *, int *, T *, T *, int *, T *, int *, T *, T *, int *);

template <class T> void run(int count, const int32_t *size, const int64_t *start, double *x, double *pos, void *syevd, void *gemm) {
#pragma omp parallel for schedule(dynamic, 1)
  for (int m = 0; m < count; m++) {
    int n = size[m], info, lw = 1 + 6 * n + 2 * n * n, li = 3 + 5 * n;
    double *a = x + start[m], *p = pos + start[m];
    size_t all = size_t(n) * n;
    std::vector<T> v(a, a + all), w(n), work(lw), s(all), part(all, T(0));
    std::vector<int> iwork(li);
    char job = 'V', lo = 'L', no = 'N', tr = 'T';
    (*reinterpret_cast<Syevd<T>>(syevd))(&job, &lo, &n, v.data(), &n, w.data(), work.data(), &lw, iwork.data(), &li, &info);
    int neg = std::lower_bound(w.begin(), w.end(), T(0)) - w.begin();
    bool top = n - neg <= neg;  // build the part with fewer eigenvalues
    int from = top ? neg : 0, k = top ? n - neg : neg;
    T one = 1, zero = 0;
    if (k) {
      for (int j = 0; j < k; j++)
        for (int i = 0; i < n; i++) s[size_t(j) * n + i] = v[size_t(from + j) * n + i] * w[from + j];
      (*reinterpret_cast<Gemm<T>>(gemm))(&no, &tr, &n, &n, &k, &one, s.data(), &n, v.data() + size_t(from) * n, &n, &zero, part.data(), &n);
    }
    for (size_t i = 0; i < all; i++) p[i] = top ? part[i] : a[i] - part[i];
  }
}

extern "C" void split(int count, const int32_t *size, const int64_t *start, double *x, double *pos, void *syevd, void *gemm, int single) {
  (single ? run<float> : run<double>)(count, size, start, x, pos, syevd, gemm);
}
