// Copied from research/lattice-energy-factor/second (commit 60ea2a54); observe() here uses vector code for the sums over bonds, about 1.6 times faster at 128 sites.
// The same function as state.py (JAX) and state.cpp of that folder, with memory: a configuration one exchange away from a stored one costs one update instead of an inverse.
//   sh build.sh
//   --state c:libfast.so --params state.bin
// The value depends on x alone, up to rounding: a stored matrix is rebuilt after 64 updates, and also when an update would divide by a small ratio.
// Two kinds of batch are recognised.  Sampler batches: row i is the next proposal of chain i.  Local-energy batches: neighbouring rows are exchanges of one common configuration.
#include "pair.cpp"
#include <cstdint>
#include <cstdio>
#include <memory>
#include <immintrin.h>
static int N, nb; static vector<double> f, Jb; static vector<int> bi, bj; static Par2 P; static Lat L;
static void neighbours();
extern "C" int qmbl_init(const char *path) {
  FILE *h = std::fopen(path, "rb"); if (!h) return 1; double a[8]; if (std::fread(a, 8, 8, h) != 8) return 2; N = int(a[0]); nb = int(a[1]); P = Par2{a[2], a[3], a[4], a[5], a[6], 0., a[7]};
  f.resize(size_t(N) * N); vector<double> b(3 * nb); if (std::fread(f.data(), 8, f.size(), h) != f.size() || std::fread(b.data(), 8, b.size(), h) != b.size()) return 3; std::fclose(h);
  bi.resize(nb); bj.resize(nb); Jb.resize(nb); for (int k = 0; k < nb; k++) { bi[k] = int(b[3 * k]); bj[k] = int(b[3 * k + 1]); Jb[k] = b[3 * k + 2]; }
  neighbours();
  L = Lat{N, N / 2, nb, bi.data(), bj.data(), Jb.data(), f.data()}; return 0;
}
// neighbours of every site: site and coupling
static vector<int> nptr, nsite, nown; static vector<double> nJ;
static void neighbours() { vector<vector<std::pair<int, double>>> v(N); for (int k = 0; k < nb; k++) { v[bi[k]].push_back({bj[k], Jb[k]}); v[bj[k]].push_back({bi[k], Jb[k]}); } nptr.assign(1, 0); nsite.clear(); nown.clear(); nJ.clear(); for (auto &a : v) { for (auto &p : a) { nsite.push_back(p.first); nown.push_back(int(nptr.size()) - 1); nJ.push_back(p.second); } nptr.push_back(int(nsite.size())); } }
#ifdef __AVX512F__
static inline void transpose8(const double *a, size_t m, __m512d *o) {
  __m512d r[8], t[8]; for (int k = 0; k < 8; k++) r[k] = _mm512_loadu_pd(a + k * m);
  for (int k = 0; k < 4; k++) { t[2 * k] = _mm512_unpacklo_pd(r[2 * k], r[2 * k + 1]); t[2 * k + 1] = _mm512_unpackhi_pd(r[2 * k], r[2 * k + 1]); }
  for (int k = 0; k < 2; k++) { __m512d e = _mm512_shuffle_f64x2(t[k], t[k + 2], 0x88), f = _mm512_shuffle_f64x2(t[k], t[k + 2], 0xdd), g = _mm512_shuffle_f64x2(t[k + 4], t[k + 6], 0x88), h = _mm512_shuffle_f64x2(t[k + 4], t[k + 6], 0xdd);
    o[k] = _mm512_shuffle_f64x2(e, g, 0x88); o[k + 4] = _mm512_shuffle_f64x2(e, g, 0xdd); o[k + 2] = _mm512_shuffle_f64x2(f, h, 0x88); o[k + 6] = _mm512_shuffle_f64x2(f, h, 0xdd); } }
#endif
// trace of a a for an m x m matrix
static double tracesq(const double *a, int m) {
  int e = 0; double z = 0;
#ifdef __AVX512F__
  e = m & ~7; __m512d s1 = _mm512_setzero_pd(), s2 = s1, q[8];
  for (int R0 = 0; R0 < e; R0 += 64) for (int C0 = R0; C0 < e; C0 += 64) for (int r0 = R0; r0 < std::min(e, R0 + 64); r0 += 8) for (int c0 = std::max(C0, r0); c0 < std::min(e, C0 + 64); c0 += 8) {
    transpose8(a + size_t(c0) * m + r0, m, q); __m512d y = _mm512_setzero_pd(); for (int k = 0; k < 8; k++) y = _mm512_fmadd_pd(_mm512_loadu_pd(a + size_t(r0 + k) * m + c0), q[k], y); if (c0 == r0) s1 = _mm512_add_pd(s1, y); else s2 = _mm512_add_pd(s2, y); }
  z = _mm512_reduce_add_pd(s1) + 2 * _mm512_reduce_add_pd(s2);
#endif
  for (int r = 0; r < m; r++) for (int c = std::max(e, r); c < m; c++) z += (c == r ? 1 : 2) * a[size_t(r) * m + c] * a[size_t(c) * m + r];
  return z; }
// y0, y1 += rows combined two by two; written with vectors because the compiler gives up on the many pointers
template <int K> static void combine(int len, const double *const *a, const double *c, double *__restrict y0, double *__restrict y1) {
  const double *r[2 * K]; double g[4 * K]; for (int l = 0; l < 2 * K; l++) r[l] = a[l]; for (int l = 0; l < 4 * K; l++) g[l] = c[l];
#pragma GCC ivdep
  for (int k = 0; k < len; k++) { double u = y0[k], v = y1[k];
#pragma GCC unroll 4
    for (int l = 0; l < K; l++) { double p = r[2 * l][k], q = r[2 * l + 1][k]; u += g[4 * l] * p + g[4 * l + 1] * q; v += g[4 * l + 2] * p + g[4 * l + 3] * q; } y0[k] = u; y1[k] = v; } }
template <int K> static void combine1(int len, const double *const *a, const double *c, double *__restrict y) {
  const double *r[K]; double g[K]; for (int l = 0; l < K; l++) { r[l] = a[l]; g[l] = c[l]; }
#pragma GCC ivdep
  for (int k = 0; k < len; k++) { double u = y[k];
#pragma GCC unroll 4
    for (int l = 0; l < K; l++) u += g[l] * r[l][k]; y[k] = u; } }
#ifdef __AVX512F__
// y0, y1 = sum over the m bonds of one up site of 2 x 2 blocks times pairs of rows; c = 4 numbers per bond.  Eight running sums, so that the additions don't wait for each other
static void rows2(int len, int m, const double *const *a, const double *c, double *y0, double *y1) {
  int k = 0; for (; k + 32 <= len; k += 32) { __m512d u[4], v[4]; for (int h = 0; h < 4; h++) u[h] = v[h] = _mm512_setzero_pd();
    for (int l = 0; l < m; l++) { const double *p = a[2 * l] + k, *q = a[2 * l + 1] + k; __m512d c0 = _mm512_set1_pd(c[4 * l]), c1 = _mm512_set1_pd(c[4 * l + 1]), c2 = _mm512_set1_pd(c[4 * l + 2]), c3 = _mm512_set1_pd(c[4 * l + 3]);
#pragma GCC unroll 4
      for (int h = 0; h < 4; h++) { __m512d P = _mm512_loadu_pd(p + 8 * h), Q = _mm512_loadu_pd(q + 8 * h); u[h] = _mm512_fmadd_pd(c0, P, u[h]); v[h] = _mm512_fmadd_pd(c2, P, v[h]); u[h] = _mm512_fmadd_pd(c1, Q, u[h]); v[h] = _mm512_fmadd_pd(c3, Q, v[h]); } }
#pragma GCC unroll 4
    for (int h = 0; h < 4; h++) { _mm512_storeu_pd(y0 + k + 8 * h, u[h]); _mm512_storeu_pd(y1 + k + 8 * h, v[h]); } }
  for (; k < len; k++) { double u = 0, v = 0; for (int l = 0; l < m; l++) { double P = a[2 * l][k], Q = a[2 * l + 1][k]; u += c[4 * l] * P + c[4 * l + 1] * Q; v += c[4 * l + 2] * P + c[4 * l + 3] * Q; } y0[k] = u; y1[k] = v; } }
static void rows1(int len, int m, const double *const *a, const double *c, double *y) {
  int k = 0; for (; k + 32 <= len; k += 32) { __m512d u[4]; for (int h = 0; h < 4; h++) u[h] = _mm512_setzero_pd(); for (int l = 0; l < m; l++) { __m512d g = _mm512_set1_pd(c[l]);
#pragma GCC unroll 4
      for (int h = 0; h < 4; h++) u[h] = _mm512_fmadd_pd(g, _mm512_loadu_pd(a[l] + k + 8 * h), u[h]); }
#pragma GCC unroll 4
    for (int h = 0; h < 4; h++) _mm512_storeu_pd(y + k + 8 * h, u[h]); }
  for (; k < len; k++) { double u = 0; for (int l = 0; l < m; l++) u += c[l] * a[l][k]; y[k] = u; } }
#endif
struct Group { int p, m; const double *row[8], *pr[4]; double c4[16], g1[4]; };     // up to four bonds of up site p
// the same three numbers as obs2_all in pair.cpp, up to rounding: bonds are grouped by up site, traces go through 8 x 8 blocks, the bonds that share a site through neighbour lists
static Obs2 observe(const State &S) {
  static thread_local avec Y, P, Y2, field; static thread_local vector<Group> grp; grp.clear(); const int n = L.n; const double *M = S.M.data(); size_t NN = size_t(N) * N, nn = size_t(n) * n; Y.resize(NN); P.resize(nn); Y2.resize(nn); field.resize(N); Obs2 o{0, 0, 0}; double *Pd = P.data();
  for (int r = 0; r < n; r++) { const double *a = M + size_t(2 * r) * N, *b = a + N; double *p = Pd + size_t(r) * n; int c = 0;
#ifdef __AVX512F__
    const __m512i ev = _mm512_setr_epi64(0, 2, 4, 6, 8, 10, 12, 14), od = _mm512_setr_epi64(1, 3, 5, 7, 9, 11, 13, 15);
    for (; c + 8 <= n; c += 8) { __m512d a0 = _mm512_loadu_pd(a + 2 * c), a1 = _mm512_loadu_pd(a + 2 * c + 8), b0 = _mm512_loadu_pd(b + 2 * c), b1 = _mm512_loadu_pd(b + 2 * c + 8); _mm512_storeu_pd(p + c, _mm512_fmsub_pd(_mm512_permutex2var_pd(a0, ev, a1), _mm512_permutex2var_pd(b0, od, b1), _mm512_mul_pd(_mm512_permutex2var_pd(a0, od, a1), _mm512_permutex2var_pd(b0, ev, b1)))); }
#endif
    for (; c < n; c++) p[c] = a[2 * c] * b[2 * c + 1] - a[2 * c + 1] * b[2 * c]; }
  // for every entry of the neighbour lists: the neighbour's slot, and its coupling if it has the same spin as the site (0 otherwise)
  static thread_local vector<int> near; static thread_local vector<double> same, all; const int total = nptr[N]; near.resize(total); same.resize(total); all.resize(total); { const int *site = nsite.data(), *own = nown.data(), *sp = S.spin.data(), *sl = S.slot.data(); const double *J = nJ.data(); int *q = near.data(); double *w = same.data(), *h = all.data();
#pragma GCC ivdep
    for (int l = 0; l < total; l++) { double z = J[l] * sp[site[l]]; q[l] = sl[site[l]]; h[l] = z; w[l] = .5 * (J[l] + z * sp[own[l]]); } }
  double di = 0; for (int i = 0; i < N; i++) { double h = 0; for (int k = nptr[i]; k < nptr[i + 1]; k++) h += all[k]; field[i] = h; di += h * S.spin[i]; } o.E = di / 8; double W = 0;
#ifdef __AVX512F__      // at most 32 neighbours per site
  for (int p = 0; p < n; p++) { int i = S.up[p]; int m = 0; const double *row[2 * 32], *pr[32]; double c[4 * 32], g1[32];
    for (int k = nptr[i]; k < nptr[i + 1]; k++) { int j = nsite[k]; if (S.spin[j] > 0) continue; double J = nJ[k], g = -.5 * J; int q = S.slot[j]; const double *a0 = M + size_t(2 * q) * N, *a1 = a0 + N, *Pq = Pd + size_t(q) * n; double r = g * Pq[p]; o.E += r; o.R += r * r;
      double *c4 = c + 4 * m; row[2 * m] = a0; row[2 * m + 1] = a1; c4[0] = g * a1[2 * p + 1]; c4[1] = -g * a0[2 * p + 1]; c4[2] = -g * a1[2 * p]; c4[3] = g * a0[2 * p]; pr[m] = Pq; g1[m] = g; m++;
      double D = 0; { const double *Pp = Pd + p, *w1 = same.data() + nptr[j], *w2 = same.data() + nptr[i]; const int *q1 = near.data() + nptr[j], *q2 = near.data() + nptr[i], d1 = nptr[j + 1] - nptr[j], d2 = nptr[i + 1] - nptr[i]; double D1 = 0, D2 = 0, D3 = 0, D4 = 0; int l = 0; for (; l + 2 <= d1; l += 2) { D1 += w1[l] * Pp[q1[l] * n]; D2 += w1[l + 1] * Pp[q1[l + 1] * n]; } if (l < d1) D1 += w1[l] * Pp[q1[l] * n]; l = 0; for (; l + 2 <= d2; l += 2) { D3 += w2[l] * Pq[q2[l]]; D4 += w2[l + 1] * Pq[q2[l + 1]]; } if (l < d2) D3 += w2[l] * Pq[q2[l]]; D = D1 + D2 + D3 + D4; }
      W += g * (Pq[p] * -.5 * (field[i] - field[j] + 2 * J) + .5 * D - .5 * J); }
    rows2(N, m, row, c, &Y[size_t(2 * p) * N], &Y[size_t(2 * p + 1) * N]); rows1(n, m, pr, g1, &Y2[size_t(p) * n]); }
#else
  for (int p = 0; p < n; p++) { int i = S.up[p]; Group G; G.p = p; G.m = 0;
    for (int k = nptr[i]; k < nptr[i + 1]; k++) { int j = nsite[k]; if (S.spin[j] > 0) continue; double J = nJ[k], g = -.5 * J; int q = S.slot[j]; const double *a0 = M + size_t(2 * q) * N, *a1 = a0 + N, *Pq = Pd + size_t(q) * n; double r = g * Pq[p]; o.E += r; o.R += r * r;
      int m = G.m; double *c4 = G.c4 + 4 * m; G.row[2 * m] = a0; G.row[2 * m + 1] = a1; c4[0] = g * a1[2 * p + 1]; c4[1] = -g * a0[2 * p + 1]; c4[2] = -g * a1[2 * p]; c4[3] = g * a0[2 * p]; G.pr[m] = Pq; G.g1[m] = g; if (++G.m == 4) { grp.push_back(G); G.m = 0; }
      double D = 0; { const double *Pp = Pd + p, *w1 = same.data() + nptr[j], *w2 = same.data() + nptr[i]; const int *q1 = near.data() + nptr[j], *q2 = near.data() + nptr[i], d1 = nptr[j + 1] - nptr[j], d2 = nptr[i + 1] - nptr[i]; double D1 = 0, D2 = 0, D3 = 0, D4 = 0; int l = 0; for (; l + 2 <= d1; l += 2) { D1 += w1[l] * Pp[q1[l] * n]; D2 += w1[l + 1] * Pp[q1[l + 1] * n]; } if (l < d1) D1 += w1[l] * Pp[q1[l] * n]; l = 0; for (; l + 2 <= d2; l += 2) { D3 += w2[l] * Pq[q2[l]]; D4 += w2[l + 1] * Pq[q2[l + 1]]; } if (l < d2) D3 += w2[l] * Pq[q2[l]]; D = D1 + D2 + D3 + D4; }
      W += g * (Pq[p] * -.5 * (field[i] - field[j] + 2 * J) + .5 * D - .5 * J); }
    if (G.m) grp.push_back(G); }
  // the products C M and g P, a block of columns at a time so that they stay in the second-level cache
  const int B = 256; std::fill(Y.begin(), Y.end(), 0.); std::fill(Y2.begin(), Y2.end(), 0.);
  for (int c = 0; c < N; c += B) { int len = std::min(B, N - c); for (const Group &G : grp) { const double *r[8]; for (int l = 0; l < 2 * G.m; l++) r[l] = G.row[l] + c; double *y0 = &Y[size_t(2 * G.p) * N + c], *y1 = y0 + N; (G.m == 4 ? combine<4> : G.m == 3 ? combine<3> : G.m == 2 ? combine<2> : combine<1>)(len, r, G.c4, y0, y1); } }
  for (const Group &G : grp) (G.m == 4 ? combine1<4> : G.m == 3 ? combine1<3> : G.m == 2 ? combine1<2> : combine1<1>)(n, G.pr, G.g1, &Y2[size_t(G.p) * n]);
#endif
  o.W = W + tracesq(Y2.data(), n) - tracesq(Y.data(), N); return o; }
// S = the state o after exchanging up site i and down site j, in one pass (State::assign and State::swap together)
static void exchanged(State &S, const State &o, int i, int j) {
  S.spin = o.spin; S.slot = o.slot; S.up = o.up; S.dn = o.dn; int n = L.n, si = o.slot[i], sj = o.slot[j], ci = 2 * si; const double *mj = o.blk(j); double q0 = mj[ci], q1 = mj[ci + 1], q2 = mj[N + ci], q3 = mj[N + ci + 1], de = q0 * q3 - q1 * q2, d = 1 / de, i0 = q3 * d, i1 = -q1 * d, i2 = -q2 * d, i3 = q0 * d; S.lg = o.lg + std::log(std::fabs(de)); S.sg = -de < 0 ? -o.sg : o.sg;
  double *u = S.w.data(), *v = S.z.data(); for (int k = 0; k < N; k++) { u[k] = i0 * mj[k] + i1 * mj[N + k]; v[k] = i2 * mj[k] + i3 * mj[N + k]; }
  for (int s = 0; s < n; s++) if (s != sj) { const double *m = &o.M[size_t(2 * s) * N], *l = m + N; double *x = &S.M[size_t(2 * s) * N], *y = x + N, a = m[ci], b = m[ci + 1], c = l[ci], e = l[ci + 1]; 
#pragma GCC ivdep
    for (int k = 0; k < N; k++) { x[k] = m[k] - (a * u[k] + b * v[k]); y[k] = l[k] - (c * u[k] + e * v[k]); } x[ci] = a * i0 + b * i2; x[ci + 1] = -(a * i1 + b * i3); y[ci] = c * i0 + e * i2; y[ci + 1] = -(c * i1 + e * i3); }
  double *x = &S.M[size_t(2 * sj) * N]; for (int k = 0; k < N; k++) { x[k] = -u[k]; x[N + k] = v[k]; } x[ci] = i0; x[ci + 1] = -i1; x[N + ci] = -i2; x[N + ci + 1] = i3;
  S.up[si] = j; S.dn[sj] = i; S.slot[j] = si; S.slot[i] = sj; S.spin[i] = -1; S.spin[j] = 1; }
struct Val { double re; int neg; };
// log|Psi| and its sign, from a state whose matrix is up to date
static Val value(const State &S, double lg, int neg) { Obs2 o = observe(S); double z = o.R / P.q, s = P.s / (1 + 1e-10 * z * z), u = o.E - P.m, v = o.W - P.w, a = 1 / (1 + z * z + v * v / (P.k * P.k)), G = -P.t * u + s * v, F = 1 + (1 - a) * (G + s * u * u); return {lg + std::min(300., a * G) + std::log(std::fabs(F)), neg ^ (F < 0)}; }
struct Slot {
  State S; Val base; vector<int8_t> x, last; Val vlast; int age = 0; Slot() : S(L), x(N), last(N) {}
  void load(const int8_t *y) { vector<int> z(y, y + N); S.set(z.data()); int odd = 0; for (int i = 0; i < N; i++) { x[i] = y[i]; if (y[i] > 0) odd ^= i & 1; } if (odd) S.sg = -S.sg; age = 0; base = value(S, S.lg, S.sg < 0); last = x; vlast = base; }
  // sites where y differs from z: first the ones that are up in z, then the ones that are down; returns the number of exchanges, or -1 if there are more than 4
  static int diff(const int8_t *y, const int8_t *z, int *u, int *d) { int a = 0, b = 0; for (int i = 0; i < N; i++) if (y[i] != z[i]) { if (z[i] > 0) { if (a == 4) return -1; u[a++] = i; } else { if (b == 4) return -1; d[b++] = i; } } return a == b ? a : -1; }
  bool move(int i, int j) { double r = S.ratio(i, j); if (!(std::fabs(r) > 1e-3) || ++age > 64) return false; S.swap(i, j); x[i] = -1; x[j] = 1; return true; }
  // one exchange away: the matrix is updated in a scratch copy, or rebuilt if the update would divide by a small ratio
  Val near(const int8_t *y, int i, int j) { static thread_local std::unique_ptr<State> A; if (!A || A->N != N) A.reset(new State(L)); double r = S.ratio(i, j); if (std::fabs(r) > 1e-6) { exchanged(*A, S, i, j); return value(*A, A->lg, A->sg < 0); }
    vector<int> z(y, y + N); A->set(z.data()); int odd = 0; for (int k = 0; k < N; k++) if (y[k] > 0) odd ^= k & 1; return value(*A, A->lg, (A->sg < 0) ^ odd); }
  bool eval(const int8_t *y, Val &v) {      // false: too far away, or an update would be inaccurate
    int u[4], d[4], k = diff(y, x.data(), u, d); if (k < 0) return false; if (k == 0) { v = base; return true; }
    if (std::equal(y, y + N, last.data())) { v = vlast; return true; }
    if (k > 1) { int a[4], b[4]; if (diff(y, last.data(), a, b) == 1 && diff(last.data(), x.data(), u, d) == 1) { if (!move(u[0], d[0])) return false; base = vlast; }      // the last proposal was accepted: its value is known
      else { while (k > 1) { if (!move(u[k - 1], d[k - 1])) return false; k--; } base = value(S, S.lg, S.sg < 0); }
      if (diff(y, x.data(), u, d) != 1) return false; }
    v = near(y, u[0], d[0]); std::copy(y, y + N, last.begin()); vlast = v; return true; }
  Val get(const int8_t *y) { Val v; if (!eval(y, v)) { load(y); v = base; } return v; }
};
static vector<std::unique_ptr<Slot>> slots;
extern "C" void logpsi(const int8_t *x, int nc, int ns, double *re, double *im) {
  auto row = [&](int k) { return x + size_t(k) * ns; }; auto put = [&](int k, Val v) { re[k] = v.re; im[k] = v.neg ? M_PI : 0; }; int u[4], d[4];
  // groups of neighbouring rows, each within one exchange of a common configuration (their majority)
  vector<int> start; vector<vector<int8_t>> centre; vector<int> lone; vector<int8_t> c(N);
  for (int k = 0; k < nc;) { int e = k;
    if (k + 2 < nc && Slot::diff(row(k), row(k + 1), u, d) >= 0 && Slot::diff(row(k), row(k + 2), u, d) >= 0) {
      for (int i = 0; i < N; i++) c[i] = int(row(k)[i]) + row(k + 1)[i] + row(k + 2)[i] > 0 ? 1 : -1; int s = 0; for (int i = 0; i < N; i++) s += c[i];
      if (s) std::copy(row(k), row(k) + N, c.begin());
      while (e < nc) { int g = Slot::diff(row(e), c.data(), u, d); if (g < 0 || g > (s ? 4 : 1)) break; e++; } }
    if (e - k < 3) { lone.push_back(k++); continue; } for (int p = k; p < e; p += 64) { start.push_back(p); start.push_back(std::min(e, p + 64)); centre.push_back(c); } k = e; }     // pieces of 64 rows, to share the work between cores
  bool chain = int(lone.size()) == nc && nc <= 4096; if (chain && int(slots.size()) < nc) slots.resize(nc);
#pragma omp parallel
  { std::unique_ptr<Slot> own;
#pragma omp for schedule(dynamic, 1) nowait
    for (int g = 0; g < int(centre.size()); g++) { if (!own) own.reset(new Slot); own->load(centre[g].data()); for (int k = start[2 * g]; k < start[2 * g + 1]; k++) { Val v; if (!own->eval(row(k), v)) { own->load(row(k)); v = own->base; } put(k, v); } }
#pragma omp for schedule(dynamic, 8)
    for (int l = 0; l < int(lone.size()); l++) { int k = lone[l]; if (chain) { if (!slots[k]) { slots[k].reset(new Slot); slots[k]->load(row(k)); } put(k, slots[k]->get(row(k))); } else { if (!own) own.reset(new Slot); own->load(row(k)); put(k, own->base); } }
  }
}
