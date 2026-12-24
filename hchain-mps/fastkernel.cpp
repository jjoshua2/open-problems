// The local energy of hchain_mps.py's make_kernel, block by block on a CPU: <x|H|psi>/<x|psi> for a matrix product state
// and a matrix product operator with conserved N and Sz. For our own measurements only; the entry uses the JAX version.
// Build: g++ -O3 -march=native -ffast-math -fopenmp -shared -fPIC -o libfastkernel.so fastkernel.cpp
#include <algorithm>
#include <cmath>
#include <immintrin.h>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <unordered_map>
#include <vector>
namespace {
const int NG = 13, GN[NG] = {0, 1, 1, -1, -1, 2, 2, 2, -2, -2, -2, 0, 0}, GZ[NG] = {0, 1, -1, 1, -1, 0, 2, -2, 0, 2, -2, 2, -2};
const int NS[4] = {0, 1, 1, 2}, ZS[4] = {0, 1, -1, 0};
struct M { int r = 0, c = 0; std::vector<double> a; };
int n; double e0; int gid[5][5];
std::vector<std::unordered_map<int, M>> A;                 // site: (N_left, Z_left, s)
std::vector<std::vector<M>> W;                             // site: [left charge][bra s][ket s]; the right charge follows
int key(int nl, int zl, int s) { return ((nl + 8) * 1024 + zl + 256) * 4 + s; }
// sums of eight scaled rows at a time: o += v[0..7] * rows
inline void rows8(const double* v, const double* q, int st, int c, double* __restrict o) {
#pragma GCC ivdep
  for (int l = 0; l < c; ++l) o[l] += v[0] * q[l] + v[1] * q[l + st] + v[2] * q[l + 2 * st] + v[3] * q[l + 3 * st]
                                    + v[4] * q[l + 4 * st] + v[5] * q[l + 5 * st] + v[6] * q[l + 6 * st] + v[7] * q[l + 7 * st];
}
void mul(const double* x, int m, int k, const double* y, int c, double f, double* out) {   // out += f x(m,k) y(k,c)
  for (int i = 0; i < m; ++i) { double* o = out + i * c; int j = 0; double v[8];
    for (; j + 8 <= k; j += 8) { for (int t = 0; t < 8; ++t) v[t] = f * x[i * k + j + t]; rows8(v, y + j * c, c, c, o); }
    for (; j < k; ++j) { double w = f * x[i * k + j]; const double* q = y + j * c; for (int l = 0; l < c; ++l) o[l] += w * q[l]; } }
}
void tmul(const double* w, int m, int k, const double* v, int c, double* out) {            // out(k,c) += w(m,k)^T v(m,c)
  for (int j = 0; j < k; ++j) { double* o = out + j * c; int i = 0; double u[8];
    for (; i + 8 <= m; i += 8) { double z = 0; for (int t = 0; t < 8; ++t) { u[t] = w[(i + t) * k + j]; z += std::fabs(u[t]); } if (z) rows8(u, v + i * c, c, c, o); }
    for (; i < m; ++i) { double f = w[i * k + j]; if (f == 0) continue; const double* q = v + i * c; for (int l = 0; l < c; ++l) o[l] += f * q[l]; } }
}
}
extern "C" int fk_init(const char* path) {
  FILE* f = fopen(path, "rb"); if (!f) return 1; int32_t h[8]; int bad = 0;
  auto rd = [&](void* p, size_t s, size_t k) { if (fread(p, s, k, f) != k) bad = 1; };
  rd(h, 4, 1); n = h[0]; rd(&e0, 8, 1); A.assign(n, {}); W.assign(n, std::vector<M>(NG * 16));
  for (auto& r : gid) for (int& v : r) v = -1;
  for (int g = 0; g < NG; ++g) gid[GN[g] + 2][GZ[g] + 2] = g;
  for (int i = 0; i < n && !bad; ++i) {
    rd(h, 4, 1); for (int b = h[0]; b > 0 && !bad; --b) { rd(h, 4, 5); M m; m.r = h[3]; m.c = h[4]; m.a.resize((size_t)m.r * m.c); rd(m.a.data(), 8, m.a.size()); A[i][key(h[1], h[2], h[0])] = std::move(m); }
    rd(h, 4, 1); for (int b = h[0]; b > 0 && !bad; --b) { rd(h, 4, 5); M m; m.r = h[3]; m.c = h[4]; m.a.resize((size_t)m.r * m.c); rd(m.a.data(), 8, m.a.size()); W[i][(h[0] * 4 + h[1]) * 4 + h[2]] = std::move(m); }
  }
  fclose(f); return bad ? 2 : 0;
}
extern "C" void fk_eloc(const int8_t* x, int B, double* out) {
#pragma omp parallel for schedule(dynamic, 8)
  for (int s = 0; s < B; ++s) {
    _mm_setcsr(_mm_getcsr() | 0x8040);                     // flush denormal numbers: they are many times slower
    const int8_t *dn = x + (size_t)s * 2 * n, *up = dn + n;
    M L[NG], R[NG]; std::vector<double> l(1, 1.0), l2, V; L[0].r = L[0].c = 1; L[0].a = {1.0};
    int nl = 0, zl = 0; bool ok = true;
    for (int i = 0; i < n && ok; ++i) {
      int a = up[i] + 2 * dn[i];
      for (auto& r : R) r.r = 0;
      for (int g = 0; g < NG; ++g) { if (!L[g].r) continue;
        int nk = nl - GN[g], zk = zl - GZ[g];
        for (int b = 0; b < 4; ++b) {
          const M& w = W[i][(g * 4 + a) * 4 + b]; if (!w.r) continue;
          auto it = A[i].find(key(nk, zk, b)); if (it == A[i].end()) continue;
          const M& t = it->second; if (t.r != L[g].c || w.r != L[g].r) continue;
          int u = GN[g] + NS[a] - NS[b], v = GZ[g] + ZS[a] - ZS[b]; int gr = gid[u + 2][v + 2];
          double sg = ((NS[a] - NS[b]) & 1) && (nk & 1) ? -1.0 : 1.0;
          V.assign((size_t)w.r * t.c, 0.0); mul(L[g].a.data(), L[g].r, t.r, t.a.data(), t.c, sg, V.data());
          M& o = R[gr]; if (!o.r) { o.r = w.c; o.c = t.c; o.a.assign((size_t)w.c * t.c, 0.0); }
          tmul(w.a.data(), w.r, w.c, V.data(), t.c, o.a.data());
        } }
      auto it = A[i].find(key(nl, zl, a)); if (it == A[i].end() || it->second.r != (int)l.size()) { ok = false; break; }
      l2.assign(it->second.c, 0.0); mul(l.data(), 1, it->second.r, it->second.a.data(), it->second.c, 1.0, l2.data()); l.swap(l2);
      double k = 0; for (double v : l) k = std::max(k, std::fabs(v)); if (k == 0) { ok = false; break; }
      for (double& v : l) v /= k;
      for (int g = 0; g < NG; ++g) { std::swap(L[g], R[g]); if (L[g].r) for (double& v : L[g].a) v /= k; }
      nl += NS[a]; zl += ZS[a];
    }
    out[s] = ok && L[0].r ? e0 + L[0].a[0] / l[0] : NAN;
  }
}
// psi(y) / psi(x) for K configurations y near one x: only the sites between the first and the last change are contracted
extern "C" void fk_ratio(const int8_t* x, const int8_t* ys, int K, double* out) {
  auto digit = [](const int8_t* c, int i) { return c[n + i] + 2 * c[i]; };
  auto order = [](const int8_t* c) { int up = 0, p = 0; for (int i = 0; i < n; ++i) { up += c[n + i]; p += c[i] * up; } return p & 1 ? -1.0 : 1.0; };
  std::vector<std::vector<double>> L(n + 1), R(n + 1); std::vector<int> N(n + 1), Z(n + 1);
  for (int i = 0; i < n; ++i) { N[i + 1] = N[i] + NS[digit(x, i)]; Z[i + 1] = Z[i] + ZS[digit(x, i)]; }
  L[0] = {1.0}; R[n] = {1.0}; bool ok = true;
  for (int i = 0; i < n && ok; ++i) { auto it = A[i].find(key(N[i], Z[i], digit(x, i))); if (it == A[i].end()) { ok = false; break; }
    const M& t = it->second; L[i + 1].assign(t.c, 0.0); mul(L[i].data(), 1, t.r, t.a.data(), t.c, 1.0, L[i + 1].data()); }
  for (int i = n - 1; i >= 0 && ok; --i) { const M& t = A[i].find(key(N[i], Z[i], digit(x, i)))->second; R[i].assign(t.r, 0.0);
    for (int a = 0; a < t.r; ++a) for (int b = 0; b < t.c; ++b) R[i][a] += t.a[(size_t)a * t.c + b] * R[i + 1][b]; }
  const double p0 = ok ? L[n][0] * order(x) : NAN;
  // sorted, so that neighbours in the list share their first sites; every thread keeps the left vectors of its last configuration
  std::vector<int> o(K); std::vector<uint64_t> h((size_t)K * 4, 0);
#pragma omp parallel for
  for (int k = 0; k < K; ++k) { o[k] = k; for (int i = 0; i < n; ++i) h[(size_t)k * 4 + i / 32] |= (uint64_t)digit(ys + (size_t)k * 2 * n, i) << (62 - 2 * (i % 32)); }
  std::sort(o.begin(), o.end(), [&](int p, int q) { return std::lexicographical_compare(&h[(size_t)p * 4], &h[(size_t)p * 4] + 4, &h[(size_t)q * 4], &h[(size_t)q * 4] + 4); });
#pragma omp parallel
  {
    _mm_setcsr(_mm_getcsr() | 0x8040);
    std::vector<std::vector<double>> l(n + 1); std::vector<int> d(n, -1), nl(n + 1), zl(n + 1); l[0] = {1.0}; nl[0] = zl[0] = 0; int have = 0;  // l[0..have] belong to d
#pragma omp for schedule(dynamic, 4096)
    for (int j = 0; j < K; ++j) {
      const int k = o[j]; const int8_t* y = ys + (size_t)k * 2 * n; int b = n - 1, a = 0;
      while (b >= 0 && digit(x, b) == digit(y, b)) --b;
      if (b < 0) { out[k] = 1; continue; }
      while (a < have && d[a] == digit(y, a)) ++a;
      have = a; bool good = ok;
      for (int i = a; i <= b && good; ++i) { int s = digit(y, i); auto it = A[i].find(key(nl[i], zl[i], s)); if (it == A[i].end()) { good = false; break; }
        const M& t = it->second; l[i + 1].assign(t.c, 0.0); mul(l[i].data(), 1, t.r, t.a.data(), t.c, 1.0, l[i + 1].data());
        d[i] = s; nl[i + 1] = nl[i] + NS[s]; zl[i + 1] = zl[i] + ZS[s]; have = i + 1; }
      double v = 0; if (good) { const auto& p = l[b + 1]; for (size_t m = 0; m < p.size(); ++m) v += p[m] * R[b + 1][m]; }
      out[k] = v * order(y) / p0;
    }
  }
}
// what the submitted state returns where the amplitude is zero: it contracts from both ends to the middle and adds 1e-300 inside every log
static double zero_logpsi(const int8_t* up, const int8_t* dn) {
  std::vector<int> d(n), N(n + 1), Z(n + 1); for (int i = 0; i < n; ++i) { d[i] = up[i] + 2 * dn[i]; N[i + 1] = N[i] + NS[d[i]]; Z[i + 1] = Z[i] + ZS[d[i]]; }
  double g = std::log(1e-300);
  for (int side = 0; side < 2; ++side) {
    std::vector<double> l(1, 1.0), r;
    for (int i = 0; i < n / 2; ++i) { const int j = side ? n - 1 - i : i; double p = 0;
      auto it = l.empty() ? A[j].end() : A[j].find(key(N[j], Z[j], d[j]));
      if (it != A[j].end() && (side ? it->second.c : it->second.r) == (int)l.size()) { const M& t = it->second; r.assign(side ? t.r : t.c, 0.0);
        for (int a = 0; a < t.r; ++a) for (int b = 0; b < t.c; ++b) { if (side) r[a] += t.a[(size_t)a * t.c + b] * l[b]; else r[b] += l[a] * t.a[(size_t)a * t.c + b]; }
        for (double z : r) p = std::max(p, std::fabs(z)); }
      if (p == 0) { l.clear(); g += std::log(1e-300); continue; }
      for (double& z : r) z /= p; l.swap(r); g += std::log(p); }
  }
  return g;
}
// log |psi| and sign of B configurations. Row k keeps the left vectors of its last configuration: a Metropolis step changes few sites
extern "C" void fk_logpsi(const int8_t* x, int B, double* la, double* sg) {
  struct Row { std::vector<std::vector<double>> l; std::vector<int> d, nl, zl; std::vector<double> lg; int have = 0; };
  static std::vector<Row> rows; if ((int)rows.size() < B) rows.resize(B);
#pragma omp parallel
  {
    _mm_setcsr(_mm_getcsr() | 0x8040);
#pragma omp for schedule(dynamic, 1)
    for (int k = 0; k < B; ++k) {
      const int8_t *dn = x + (size_t)k * 2 * n, *up = dn + n; Row& w = rows[k]; bool good = true;
      if (w.l.empty()) { w.l.resize(n + 1); w.d.assign(n, -1); w.nl.assign(n + 1, 0); w.zl = w.nl; w.lg.assign(n + 1, 0.0); w.l[0] = {1.0}; }
      int a = 0; while (a < w.have && w.d[a] == up[a] + 2 * dn[a]) ++a;
      w.have = a;
      for (int i = a; i < n; ++i) { int s = up[i] + 2 * dn[i]; auto it = A[i].find(key(w.nl[i], w.zl[i], s)); if (it == A[i].end()) { good = false; break; }
        const M& t = it->second; auto& v = w.l[i + 1]; v.assign(t.c, 0.0); mul(w.l[i].data(), 1, t.r, t.a.data(), t.c, 1.0, v.data());
        double p = 0; for (double z : v) p = std::max(p, std::fabs(z)); if (p == 0) { good = false; break; }
        for (double& z : v) z /= p;
        w.lg[i + 1] = w.lg[i] + std::log(p); w.d[i] = s; w.nl[i + 1] = w.nl[i] + NS[s]; w.zl[i + 1] = w.zl[i] + ZS[s]; w.have = i + 1; }
      int u = 0, p = 0; for (int i = 0; i < n; ++i) { u += up[i]; p += dn[i] * u; }
      double v = good ? w.l[n][0] : 0; if (v == 0) { la[k] = zero_logpsi(up, dn); sg[k] = 1; continue; }   // never exactly zero in the submitted state's log
      la[k] = w.lg[n] + std::log(std::fabs(v)); sg[k] = v * (p & 1 ? -1.0 : 1.0) < 0 ? -1.0 : 1.0;
    }
  }
}
