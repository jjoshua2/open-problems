// Longer-range fields V_f(i) = sum_z wt[z] A(i + v_z), A = charge q, staggered spin or p = q^2, and features sum_i B_i V_f(i) V_g(i).
#include <cmath>
#include <cstdint>
#include <cstring>
#include <vector>
#include <omp.h>
struct X { int L, nf, R; const int *src, *cnt, *nb, *ce; const double* wt; const int8_t* stag; int nt; const int* term; int K;   // nb, ce [f][i][R]: partner sites of centre i, centres that see site i; term (B, f, g, feature)
  double A(int f, int st, int j) const { double q = up(st) + dn(st) - 1; return src[f] == 0 ? q : src[f] == 1 ? stag[j] * (up(st) - dn(st)) : q * q; }
  void V(const int8_t* s, double* v) const { for (int f = 0; f < nf; f++) for (int i = 0; i < L; i++) { double a = 0; for (int z = 0; z < cnt[f]; z++) { int j = nb[((size_t)f * L + i) * R + z]; a += wt[f * R + z] * A(f, s[j], j); } v[i * nf + f] = a; } }
  static double Bv(int b, int st) { double q = up(st) + dn(st) - 1; return b == 0 ? q : q * q; } };
struct Work { std::vector<float> tmp, base, bq; std::vector<int> f1, g1; std::vector<double> V, dV, d; std::vector<int> t; std::vector<char> in; };
static void delta(const X& x, const int8_t* s, Work& w, int a, int b, int na, int nb) { int nf = x.nf; w.t.clear(); auto touch = [&](int i) { if (!w.in[i]) { w.in[i] = 1; w.t.push_back(i); } }; touch(a); touch(b);
  for (int e = 0; e < 2; e++) { int j = e ? b : a, n = e ? nb : na; for (int f = 0; f < nf; f++) { double dA = x.A(f, n, j) - x.A(f, s[j], j); if (dA == 0) continue; for (int z = 0; z < x.cnt[f]; z++) { int i = x.ce[((size_t)f * x.L + j) * x.R + z]; touch(i); w.dV[i * nf + f] += x.wt[f * x.R + z] * dA; } } }
  int nt = x.nt; std::fill(w.tmp.begin(), w.tmp.end(), 0.f); float V0[512]; const int *F1 = w.f1.data(), *G1 = w.g1.data(); const float* bq = w.bq.data();
  for (int i : w.t) { int st = s[i], sn = i == a ? na : i == b ? nb : st; float q0 = up(st) + dn(st) - 1, q1 = up(sn) + dn(sn) - 1, p0 = q0 * q0, p1 = q1 * q1; w.in[i] = 0; double* dv = &w.dV[(size_t)i * nf]; if (p0 == 0 && p1 == 0) { for (int f = 0; f < nf; f++) dv[f] = 0; continue; }
    const double* v = &w.V[(size_t)i * nf]; for (int f = 0; f < nf; f++) { V0[f] = v[f] + dv[f]; dv[f] = 0; } const float* b0 = &w.base[(size_t)i * nt]; float* o = w.tmp.data();
    #pragma omp simd
    for (int k = 0; k < nt; k++) o[k] += (bq[k] * q1 + (1 - bq[k]) * p1) * V0[F1[k]] * V0[G1[k]] - (bq[k] * q0 + (1 - bq[k]) * p0) * b0[k]; }
  std::fill(w.d.begin(), w.d.end(), 0.); for (int k = 0; k < nt; k++) w.d[x.term[4 * k + 3]] += w.tmp[k]; }
