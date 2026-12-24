// log psi and local energy of an MPS on the spin-orbital chain up_0 dn_0 up_1 dn_1 ..., sectors (N, Z, g).
// g++ -O3 -march=native -ffast-math -fopenmp -shared -fPIC -o libeng.so eng.cpp
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <vector>
#include <immintrin.h>
using std::vector;
namespace {
struct B { int r = 0, c = 0; const double* a = nullptr; };
int n, n2, Ne; double e0; vector<double> dat, h, V; vector<int> sy;
const int NM = 32, ZM = 16; vector<B> T;                    // [site][occ][N][Z+ZM][g]
inline int sid(int N, int Z, int g) { return (N * (2 * ZM + 1) + Z + ZM) * 4 + g; }
const int NS = NM * (2 * ZM + 1) * 4;
inline const B& bl(int j, int o, int N, int Z, int g) { static const B none; return (N < 0 || N >= NM || Z < -ZM || Z > ZM) ? none : T[(size_t)(j * 2 + o) * NS + sid(N, Z, g)]; }
inline double er(int p, int q, int r, int s) { return V[((size_t)(p * n + q) * n + r) * n + s]; }
// out(m,c) += x(m,k) y(k,c)
void mul(const double* x, int m, int k, const double* y, int c, double* out) {
  for (int i = 0; i < m; ++i) { double* __restrict o = out + (size_t)i * c; const double* xi = x + (size_t)i * k; int j = 0;
    for (; j + 4 <= k; j += 4) { const double *q0 = y + (size_t)j * c, *q1 = q0 + c, *q2 = q1 + c, *q3 = q2 + c; double a = xi[j], b = xi[j+1], d = xi[j+2], e = xi[j+3];
      if (a == 0 && b == 0 && d == 0 && e == 0) continue;
#pragma GCC ivdep
      for (int l = 0; l < c; ++l) o[l] += a * q0[l] + b * q1[l] + d * q2[l] + e * q3[l]; }
    for (; j < k; ++j) { double a = xi[j]; const double* q = y + (size_t)j * c; for (int l = 0; l < c; ++l) o[l] += a * q[l]; } } }
void mvr(const B& t, const double* v, double* out) { for (int i = 0; i < t.r; ++i) { double s = 0; const double* a = t.a + (size_t)i * t.c; for (int j = 0; j < t.c; ++j) s += a[j] * v[j]; out[i] = s; } }
struct Q { int N, Z, g; };
struct Grp { int r = 0; vector<double> v; vector<int> i, j; };       // rows of vectors with their two positions
}
extern "C" void eng_init(int n_, int Ne_, double e0_, const double* h_, const double* V_, const int* sym, int nb, const int* meta, const double* d, int64_t nd) {
  n = n_; n2 = 2 * n; Ne = Ne_; e0 = e0_; h.assign(h_, h_ + n * n); V.assign(V_, V_ + (size_t)n * n * n * n); sy.assign(sym, sym + n);
  dat.assign(d, d + nd); T.assign((size_t)n2 * 2 * NS, B()); size_t o = 0;
  for (int b = 0; b < nb; ++b) { const int* m = meta + 7 * b; B& t = T[(size_t)(m[0] * 2 + m[1]) * NS + sid(m[2], m[3], m[4])]; t.r = m[5]; t.c = m[6]; t.a = dat.data() + o; o += (size_t)m[5] * m[6]; }
}
// x: n down then n up. la, sg: log|psi| and sign in NetKet's order; e: local energy (nullptr: skip)
extern "C" void eng_run(const int8_t* x, int64_t M, double* la, double* sg, double* eo) {
#pragma omp parallel
  { _mm_setcsr(_mm_getcsr() | 0x8040);
#pragma omp for schedule(dynamic, 4)
  for (int64_t c = 0; c < M; ++c) {
    const int8_t *dn = x + c * n2, *up = dn + n; int o[256]; Q S[257]; S[0] = {0, 0, 0}; int cu = 0, od = 0;
    for (int i = 0; i < n; ++i) { o[2*i] = up[i]; o[2*i+1] = dn[i]; cu += up[i]; if (dn[i]) od += cu; }
    for (int j = 0; j < n2; ++j) S[j+1] = {S[j].N + o[j], S[j].Z + (o[j] ? (j & 1 ? -1 : 1) : 0), S[j].g ^ (o[j] ? sy[j/2] : 0)};
    double osg = od % 2 ? -1 : 1;
    vector<vector<double>> L0(n2 + 1), R0(n2 + 1); L0[0] = {1.0}; bool ok = true; double lg = 0;
    for (int j = 0; j < n2; ++j) { const B& t = bl(j, o[j], S[j].N, S[j].Z, S[j].g); if (!t.a) { ok = false; break; }
      L0[j+1].assign(t.c, 0.0); mul(L0[j].data(), 1, t.r, t.a, t.c, L0[j+1].data());
      if (!eo) { double m = 1e-300; for (double v : L0[j+1]) m = std::max(m, std::fabs(v)); lg += std::log(m); for (double& v : L0[j+1]) v /= m; } }
    double psi = ok ? L0[n2][0] : 0.0; la[c] = std::log(std::fabs(psi) + 1e-300) + lg; sg[c] = (psi < 0 ? -1 : 1) * osg;
    if (!eo) continue;
    // diagonal and mean field of the occupied orbitals
    vector<int> oc; for (int j = 0; j < n2; ++j) if (o[j]) oc.push_back(j);
    double ed = e0; for (int a : oc) { ed += h[a/2*(n+1)]; for (int b : oc) { ed += 0.5 * er(a/2, a/2, b/2, b/2); if (((a ^ b) & 1) == 0) ed -= 0.5 * er(a/2, b/2, b/2, a/2); } }
    if (psi == 0) { eo[c] = ed; continue; }
    vector<int> z(n2), pr(n2 + 1); pr[0] = 0; for (int j = 0; j < n2; ++j) { z[j] = o[j] ? 1 : -1; pr[j+1] = pr[j] + o[j]; }
    auto par = [&](int i, int j) { return (pr[j] - pr[i+1]) & 1 ? -1.0 : 1.0; };
    auto D = [&](int j) { int s = o[j] ? -1 : 1; return Q{s, j & 1 ? -s : s, sy[j/2]}; };            // change of (N, Z, g) by the flip at j
    // right vectors: R0[b] for x, R1[b][l] with the flip at l >= b (space of bond b)
    R0[n2] = {1.0}; vector<vector<vector<double>>> R1(n2 + 1); R1[n2].resize(n2);
    for (int b = n2 - 1; b >= 0; --b) {
      const B& t = bl(b, o[b], S[b].N, S[b].Z, S[b].g); R0[b].resize(t.r); mvr(t, R0[b+1].data(), R0[b].data()); R1[b].resize(n2);
      for (int l = b; l < n2; ++l) { Q d = D(l); const B& u = bl(b, l == b ? 1 - o[b] : o[b], S[b].N - d.N, S[b].Z - d.Z, S[b].g ^ d.g);
        const vector<double>& v = l == b ? R0[b+1] : R1[b+1][l]; if (!u.a || (int)v.size() != u.c) continue; R1[b][l].resize(u.r); mvr(u, v.data(), R1[b][l].data()); } }
    double E = 0;
    vector<Grp> G(5 * 5 * 4), G2(5 * 5 * 4); auto gi = [](Q d) { return ((d.N + 2) * 5 + d.Z + 2) * 4 + d.g; };
    vector<vector<double>> L1(n2);                          // one flip at i, space of the current bond
    vector<double> A, C;
    for (int k = 0; k < n2; ++k) {                          // bond k, left of site k
      // singles: flips at i < k and at k
      for (int i = k & 1; i < k; i += 2) { if (o[i] == o[k] || sy[i/2] != sy[k/2] || L1[i].empty()) continue;
        const vector<double>& r = R1[k][k]; if (r.size() != L1[i].size()) continue;
        double a = 0; for (size_t t = 0; t < r.size(); ++t) a += r[t] * L1[i][t]; if (a == 0) continue;
        int p = i/2, q = k/2; double f = h[p*n+q]; for (int m : oc) { if (m == i || m == k) continue; f += er(p, q, m/2, m/2); if (((m ^ i) & 1) == 0) f -= er(p, m/2, m/2, q); }
        E += f * par(i, k) * a; }
      // doubles: flips i < j < k < l
      for (int s = 0; s < 5 * 5 * 4; ++s) { Grp& g = G[s]; if (g.i.empty()) continue; int N = s / 20 - 2, Z = s / 4 % 5 - 2, gg = s % 4; int w = g.r, m = g.i.size();
        vector<int> ls; vector<double> R; Q dk = D(k);
        for (int l = k + 1; l < n2; ++l) { Q d = D(l); if (dk.N + d.N != -N || dk.Z + d.Z != -Z || (dk.g ^ d.g) != gg) continue;
          const B& u = bl(k, 1 - o[k], S[k].N + N, S[k].Z + Z, S[k].g ^ gg); const vector<double>& v = R1[k+1][l]; if (!u.a || (int)v.size() != u.c || u.r != w) continue;
          size_t t = R.size(); R.resize(t + w); mvr(u, v.data(), &R[t]); double f = z[k] * par(k, l); for (int q = 0; q < w; ++q) R[t+q] *= f; ls.push_back(l); }
        int r = ls.size(); if (!r) continue; A.assign((size_t)m * r, 0.0); C.assign((size_t)m * w, 0.0);
        for (int a = 0; a < m; ++a) { int i = g.i[a], j = g.j[a], pi = i/2, pj = j/2, pk = k/2; bool ij = !((i ^ j) & 1), ik = !((i ^ k) & 1), jk = !((j ^ k) & 1);
          for (int b = 0; b < r; ++b) { int l = ls[b], pl = l/2; bool il = !((i ^ l) & 1), jl = !((j ^ l) & 1), kl = !((k ^ l) & 1); double f = 0;
            if (o[i] == o[j]) { if (ik && jl) f -= er(pi, pk, pj, pl); if (il && jk) f += er(pi, pl, pj, pk); }
            else if (o[i] == o[k]) { if (ij && kl) f += er(pi, pj, pk, pl); if (il && jk) f -= er(pi, pl, pk, pj); }
            else { if (ij && kl) f -= er(pi, pj, pk, pl); if (ik && jl) f += er(pi, pk, pj, pl); }
            A[(size_t)a * r + b] = f; } }
        mul(A.data(), m, r, R.data(), w, C.data()); double e = 0; const double* v = g.v.data(); size_t t = (size_t)m * w;
        for (size_t q = 0; q < t; ++q) e += v[q] * C[q]; E += e; }
      // move to bond k + 1
      for (Grp& g : G2) { g.r = 0; g.v.clear(); g.i.clear(); g.j.clear(); }
      for (int s = 0; s < 5 * 5 * 4; ++s) { Grp& g = G[s]; if (g.i.empty()) continue; int N = s / 20 - 2, Z = s / 4 % 5 - 2, gg = s % 4;
        const B& t = bl(k, o[k], S[k].N + N, S[k].Z + Z, S[k].g ^ gg); if (!t.a || t.r != g.r) continue; Grp& u = G2[s]; u.r = t.c; u.i.swap(g.i); u.j.swap(g.j);
        u.v.assign(u.i.size() * t.c, 0.0); mul(g.v.data(), u.i.size(), t.r, t.a, t.c, u.v.data()); }
      Q dk = D(k);
      for (int i = 0; i < k; ++i) { if (L1[i].empty()) continue; Q d = D(i); int N = S[k].N + d.N, Z = S[k].Z + d.Z, gg = S[k].g ^ d.g;
        const B& t = bl(k, 1 - o[k], N, Z, gg);
        if (t.a && t.r == (int)L1[i].size()) { Grp& u = G2[gi({d.N + dk.N, d.Z + dk.Z, d.g ^ dk.g})]; if (u.i.empty() || u.r == t.c) { u.r = t.c; size_t q = u.v.size(); u.v.resize(q + t.c, 0.0);
            mul(L1[i].data(), 1, t.r, t.a, t.c, &u.v[q]); double f = z[i] * par(i, k); for (int w = 0; w < t.c; ++w) u.v[q+w] *= f; u.i.push_back(i); u.j.push_back(k); } }
        const B& t2 = bl(k, o[k], N, Z, gg); if (!t2.a || t2.r != (int)L1[i].size()) { L1[i].clear(); continue; }
        vector<double> v(t2.c, 0.0); mul(L1[i].data(), 1, t2.r, t2.a, t2.c, v.data()); L1[i].swap(v); }
      const B& t = bl(k, 1 - o[k], S[k].N, S[k].Z, S[k].g); if (t.a) { L1[k].assign(t.c, 0.0); mul(L0[k].data(), 1, t.r, t.a, t.c, L1[k].data()); }
      G.swap(G2);
    }
    eo[c] = ed + E / psi;
  } }
}
