// Permutation operators on n spin-1/2 sites in one S^z sector.  Shared library for optimize.py.
#include <cstdint>
#include <cstring>
#include <vector>
using namespace std;
typedef uint32_t S;
extern "C" {
// states of n sites with m up spins, in increasing order; index[] over all 2^n
int64_t sector(int n, int m, S* states, int32_t* index) {
  int64_t d = 0;
  for (S s = 0; s < (S(1) << n); s++) {
    if (__builtin_popcount(s) == m) { if (states) { states[d] = s; index[s] = d; } d++; }
  }
  return d;
}
static inline S swap(S s, int a, int b) { S x = ((s >> a) ^ (s >> b)) & 1; return s ^ ((x << a) | (x << b)); }
// Split the sector by commuting symmetries of order two: ng site permutations gp (n entries each) and,
// if flip, the reversal of all spins.  chi[] = +-1 per generator.  Returns the number of basis states;
// rep[] their representatives, size[] the orbit sizes, ix[s] the basis index of any state (-1: absent), sg[s] its sign.
int64_t reduce(int n, int64_t d, const S* st, int ng, const int8_t* gp, int flip, const int8_t* chi, S* rep, double* size, int32_t* ix, int8_t* sg) {
  int m = ng + flip, G = 1 << m; int64_t r = 0; S all = (S(1) << n) - 1;
  for (int64_t i = 0; i < d; i++) ix[st[i]] = -2;
  for (int64_t i = 0; i < d; i++) {
    S s = st[i]; if (ix[s] != -2) continue;
    S t[64]; int8_t c[64]; t[0] = s; c[0] = 1; int k = 1; bool good = true;
    for (int g = 0; g < m; g++) {
      for (int j = 0; j < (1 << g); j++) {
        S u = 0;
        if (g < ng) { for (int b = 0; b < n; b++) if ((t[j] >> b) & 1) u |= S(1) << gp[g * n + b]; }
        else u = all & ~t[j];
        t[(1 << g) + j] = u; c[(1 << g) + j] = c[j] * chi[g];
      }
    }
    (void)k; int same = 0;
    for (int j = 0; j < G; j++) if (t[j] == s) { same++; if (c[j] != 1) good = false; }
    for (int j = 0; j < G; j++) { ix[t[j]] = good ? (int32_t)r : -1; sg[t[j]] = c[j]; }
    if (good) { rep[r] = s; size[r] = (double)(G / same); r++; }
  }
  return r;
}
// y = sum_k w_k P_k x for nv vectors (state-major), in a symmetry sector; the sum must commute with the symmetry.
// P_k is a product of up to 3 swaps, sw[6 k ..], a = b meaning none.  f = sqrt(orbit size).
void apply(int64_t d, const S* rep, const double* f, const int32_t* ix, const int8_t* sg, int64_t K, const int8_t* sw, const double* w, int nv, const double* x, double* y) {
#pragma omp parallel for schedule(static)
  for (int64_t i = 0; i < d; i++) {
    double* yi = y + i * nv;
    for (int v = 0; v < nv; v++) yi[v] = 0;
    S s = rep[i];
    for (int64_t k = 0; k < K; k++) {
      const int8_t* q = sw + 6 * k;
      S t = swap(swap(swap(s, q[0], q[1]), q[2], q[3]), q[4], q[5]);
      int32_t j = ix[t]; if (j < 0) continue;
      const double* xj = x + (int64_t)j * nv; double c = w[k] * sg[t] * f[i] / f[j];
      for (int v = 0; v < nv; v++) yi[v] += c * xj[v];
    }
  }
}
// out[o, a, b] = <x_a | sum of P_k in group o | x_b>, symmetrised; first[o] .. first[o+1] are the members of group o
void project(int64_t d, const S* rep, const double* f, const int32_t* ix, const int8_t* sg, int64_t O, const int64_t* first, const int8_t* sw, int nv, const double* x, double* out) {
#pragma omp parallel for schedule(dynamic)
  for (int64_t o = 0; o < O; o++) {
    vector<double> m(nv * nv, 0.0), y(nv);
    for (int64_t i = 0; i < d; i++) {
      for (int v = 0; v < nv; v++) y[v] = 0;
      for (int64_t k = first[o]; k < first[o + 1]; k++) {
        const int8_t* q = sw + 6 * k;
        S t = swap(swap(swap(rep[i], q[0], q[1]), q[2], q[3]), q[4], q[5]);
        int32_t j = ix[t]; if (j < 0) continue;
        const double* b = x + (int64_t)j * nv; double c = sg[t] * f[i] / f[j];
        for (int v = 0; v < nv; v++) y[v] += c * b[v];
      }
      const double* a = x + i * nv;
      for (int u = 0; u < nv; u++) { double c = a[u]; double* r = &m[u * nv]; for (int v = 0; v < nv; v++) r[v] += c * y[v]; }
    }
    for (int u = 0; u < nv; u++) for (int v = 0; v < nv; v++) out[(o * nv + u) * nv + v] = 0.5 * (m[u * nv + v] + m[v * nv + u]);
  }
}
}
