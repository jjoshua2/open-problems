#include <cstdint>
static inline int up(int s) { return s & 1; }
static inline int dn(int s) { return (s >> 1) & 1; }
#include "ext.h"
extern "C" void ext(int L, const int* nn, int nf, int R, const int* src, const int* cnt, const int* nb, const int* ce, const double* wt, const int8_t* stag, int nt, const int* term, int K, int n, const int8_t* conf, const float* r, double* O, double* D, int nl, const double* lam, float* dhop, const int64_t* ptr) {   // dhop (optional): lam . (feature change) for every allowed hop, in hop order
  X x{L, nf, R, src, cnt, nb, ce, wt, stag, nt, term, K};
  #pragma omp parallel
  { Work w; w.V.resize((size_t)L * nf); w.dV.assign((size_t)L * nf, 0.); w.d.resize(K); w.in.assign(L, 0); w.tmp.resize(nt); w.base.resize((size_t)L * nt); for (int k = 0; k < nt; k++) { w.f1.push_back(term[4 * k + 1]); w.g1.push_back(term[4 * k + 2]); w.bq.push_back(term[4 * k] == 0); }
    #pragma omp for schedule(dynamic, 4)
    for (int z = 0; z < n; z++) { const int8_t* s = conf + (size_t)z * L; x.V(s, w.V.data()); double *o = O + (size_t)z * K, *dd = D + (size_t)z * K; for (int k = 0; k < K; k++) o[k] = dd[k] = 0;
      for (int i = 0; i < L; i++) for (int k = 0; k < nt; k++) { const int* t = term + 4 * k; double y = w.V[i * nf + t[1]] * w.V[i * nf + t[2]]; w.base[(size_t)i * nt + k] = y; o[t[3]] += X::Bv(t[0], s[i]) * y; }
      int64_t h = ptr ? ptr[z] : 0; for (int i = 0; i < L; i++) for (int k = 0; k < 8; k++) { int j = nn[4 * i + k / 2], bit = 1 + k % 2; if (!(s[i] & bit) || (s[j] & bit)) continue; double a = r[(size_t)z * 8 * L + 8 * i + k]; delta(x, s, w, i, j, s[i] ^ bit, s[j] ^ bit); for (int q = 0; q < K; q++) dd[q] += a * w.d[q]; if (dhop) { for (int l = 0; l < nl; l++) { double b = 0; for (int q = 0; q < K; q++) b += lam[l * K + q] * w.d[q]; dhop[h * nl + l] = b; } h++; } } } } }
