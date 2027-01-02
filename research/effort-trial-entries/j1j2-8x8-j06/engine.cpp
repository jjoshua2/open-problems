// Sum over components k and lattice images g of  sign * det f_k(up,down) * exp(Jastrow_k + sum log 2cosh theta_k)
// 64 spins, 32 up. Everything is computed in the frame of the moved configuration x' = g x.
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#include <algorithm>
#include <immintrin.h>
#include <type_traits>
#include <omp.h>
using std::vector;
constexpr int N = 64, NH = 32;
typedef uint64_t u64;
#ifdef DFLOAT   // determinants in single precision
typedef float DT; typedef __m512 VT; constexpr int VL = 16; typedef __mmask16 VM;
#define V_(f) _mm512_##f##_ps
static inline VT vgather(const int32_t *i, const DT *p) { return _mm512_i32gather_ps(_mm512_load_si512(i), p, 4); }
constexpr int REFRESH = 12; constexpr double DLO = 0.02, DHI = 50;
#else
typedef double DT; typedef __m512d VT; constexpr int VL = 8; typedef __mmask8 VM;
#define V_(f) _mm512_##f##_pd
static inline VT vgather(const int32_t *i, const DT *p) { return _mm512_i32gather_pd(_mm256_load_si256((const __m256i *)i), p, 8); }
constexpr int REFRESH = 60; constexpr double DLO = 1e-3, DHI = 1e3;
#endif
constexpr int NZ = NH / VL;

template <class R> struct alignas(64) Img {
  DT inv[NH][NH];     // inv[b][a]: b = down index, a = up index
  R h[N];                 // Jastrow field
  alignas(64) int32_t u[NH], d[NH]; uint8_t pu[N], pd[N];
  double amp;             // relative amplitude with sign
};
template <class R> struct Comp {
  int G = 0, H = 0;
  vector<uint8_t> perm;   // [G][64]
  alignas(64) R f[N][N];
  alignas(64) DT fd[N][N];
  alignas(64) R v[N][N];
  alignas(64) R ev[N][N]; // exp(-4 v)
  R *W = nullptr, *E = nullptr, *Ei = nullptr;     // [64][H]
  vector<int> mf, mv, mw; // parameter index of each table entry, -1 = none
  void alloc(int H_) {
    H = H_;
    size_t s = std::max(1, H) * N * sizeof(R) + 64; s = (s + 63) / 64 * 64;
    W = (R *)aligned_alloc(64, s); E = (R *)aligned_alloc(64, s); Ei = (R *)aligned_alloc(64, s);
  }
};
struct Rng { u64 s; u64 next() { u64 z = (s += 0x9E3779B97F4A7C15ull); z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ull; z = (z ^ (z >> 27)) * 0x94D049BB133111EBull; return z ^ (z >> 31); }
  double uni() { return (next() >> 11) * 0x1.0p-53; } };

// inverse in place with partial pivoting; returns log|det| and sign
template <class R> static inline void inv32(R A[NH][NH], double &ld, double &sg) {
  int piv[NH]; double det = 1; ld = 0; 
  for (int k = 0; k < NH; k++) {
    int p = k; R m = std::fabs(A[k][k]);
    for (int i = k + 1; i < NH; i++) { R t = std::fabs(A[i][k]); if (t > m) { m = t; p = i; } }
    piv[k] = p;
    if (p != k) { for (int c = 0; c < NH; c++) { R t = A[k][c]; A[k][c] = A[p][c]; A[p][c] = t; } det = -det; }
    R d = A[k][k]; if (std::fabs(d) < R(1e-25)) d = d < 0 ? R(-1e-25) : R(1e-25);
    det *= d; R id = R(1) / d; A[k][k] = 1;
    for (int c = 0; c < NH; c++) A[k][c] *= id;
    for (int i = 0; i < NH; i++) if (i != k) { R x = A[i][k]; A[i][k] = 0; for (int c = 0; c < NH; c++) A[i][c] -= x * A[k][c]; }
  }
  for (int k = NH - 1; k >= 0; k--) if (piv[k] != k) { int p = piv[k]; for (int r = 0; r < NH; r++) std::swap(A[r][k], A[r][p]); }
  ld = std::log(std::fabs(det)); sg = det < 0 ? -1 : 1;
}

static inline float rmul(__m512 a) { return _mm512_reduce_mul_ps(a); }
static inline void inv32f(float A[NH][NH], double &ld, double &sg) {
  // exchange steps with the pivot chosen along the row; Inv[p_k][l] = B[k][p_l]
  int32_t p[NH]; double det = 1; uint32_t freec = 0xffffffffu; const __m512 absm = _mm512_castsi512_ps(_mm512_set1_epi32(0x7fffffff));
  for (int k = 0; k < NH; k++) {
    __m512 r0 = _mm512_load_ps(A[k]), r1 = _mm512_load_ps(A[k] + 16);
    __m512 a0 = _mm512_maskz_and_ps((__mmask16)freec, r0, absm), a1 = _mm512_maskz_and_ps((__mmask16)(freec >> 16), r1, absm);
    float m = _mm512_reduce_max_ps(_mm512_max_ps(a0, a1)); __m512 mm = _mm512_set1_ps(m);
    uint32_t eq = (uint32_t)_mm512_cmpeq_ps_mask(a0, mm) | ((uint32_t)_mm512_cmpeq_ps_mask(a1, mm) << 16); eq &= freec;
    int c = __builtin_ctz(eq | (eq ? 0 : freec)); p[k] = c; freec &= ~(1u << c);
    float d = A[k][c]; if (std::fabs(d) < 1e-25f) d = d < 0 ? -1e-25f : 1e-25f; det *= d; float id = 1.0f / d;
    __mmask16 k0 = c < 16 ? (1 << c) : 0, k1 = c < 16 ? 0 : (1 << (c - 16)); __m512 mi = _mm512_set1_ps(-id), pi = _mm512_set1_ps(id);
    r0 = _mm512_mask_mov_ps(_mm512_mul_ps(r0, mi), k0, pi); r1 = _mm512_mask_mov_ps(_mm512_mul_ps(r1, mi), k1, pi);
    __mmask16 n0 = ~k0, n1 = ~k1;
    for (int i = 0; i < NH; i++) { if (i == k) continue; __m512 t = _mm512_set1_ps(A[i][c]);
      __m512 x0 = _mm512_maskz_loadu_ps(n0, A[i]), x1 = _mm512_maskz_loadu_ps(n1, A[i] + 16);
      _mm512_store_ps(A[i], _mm512_fmadd_ps(t, r0, x0)); _mm512_store_ps(A[i] + 16, _mm512_fmadd_ps(t, r1, x1)); }
    _mm512_store_ps(A[k], r0); _mm512_store_ps(A[k] + 16, r1);
  }
  alignas(64) float B[NH][NH]; __m512i i0 = _mm512_loadu_si512(p), i1 = _mm512_loadu_si512(p + 16);
  for (int k = 0; k < NH; k++) { __m512 r0 = _mm512_load_ps(A[k]), r1 = _mm512_load_ps(A[k] + 16); _mm512_store_ps(B[p[k]], _mm512_permutex2var_ps(r0, i0, r1)); _mm512_store_ps(B[p[k]] + 16, _mm512_permutex2var_ps(r0, i1, r1)); }
  memcpy(A, B, sizeof B);
  uint32_t seen = 0; int odd = 0; for (int k = 0; k < NH; k++) if (!(seen >> k & 1)) { int c = k, len = 0; while (!(seen >> c & 1)) { seen |= 1u << c; c = p[c]; len++; } odd ^= (len - 1) & 1; }
  if (odd) det = -det; ld = std::log(std::fabs(det)); sg = det < 0 ? -1 : 1;
}
template <> inline void inv32<float>(float A[NH][NH], double &ld, double &sg) { inv32f(A, ld, sg); }

static inline void inv32d(double A[NH][NH], double &ld, double &sg) {
  int64_t p[NH]; double det = 1; uint32_t freec = 0xffffffffu; const __m512d absm = _mm512_castsi512_pd(_mm512_set1_epi64(0x7fffffffffffffffLL));
  for (int k = 0; k < NH; k++) {
    __m512d r[4], a[4]; for (int z = 0; z < 4; z++) { r[z] = _mm512_load_pd(A[k] + 8 * z); a[z] = _mm512_maskz_and_pd((__mmask8)(freec >> (8 * z)), r[z], absm); }
    __m512d mm = _mm512_set1_pd(_mm512_reduce_max_pd(_mm512_max_pd(_mm512_max_pd(a[0], a[1]), _mm512_max_pd(a[2], a[3]))));
    uint32_t eq = 0; for (int z = 0; z < 4; z++) eq |= (uint32_t)_mm512_cmpeq_pd_mask(a[z], mm) << (8 * z); eq &= freec;
    int c = __builtin_ctz(eq ? eq : freec); p[k] = c; freec &= ~(1u << c);
    double d = A[k][c]; if (std::fabs(d) < 1e-60) d = d < 0 ? -1e-60 : 1e-60; det *= d; double id = 1.0 / d;
    __m512d mi = _mm512_set1_pd(-id), pi = _mm512_set1_pd(id); uint32_t bit = 1u << c, nb = ~bit;
    for (int z = 0; z < 4; z++) r[z] = _mm512_mask_mov_pd(_mm512_mul_pd(r[z], mi), (__mmask8)(bit >> (8 * z)), pi);
    __mmask8 n0 = nb, n1 = nb >> 8, n2 = nb >> 16, n3 = nb >> 24;
    for (int i = 0; i < NH; i++) { if (i == k) continue; double *w = A[i]; __m512d t = _mm512_set1_pd(w[c]);
      __m512d x0 = _mm512_fmadd_pd(t, r[0], _mm512_maskz_load_pd(n0, w)), x1 = _mm512_fmadd_pd(t, r[1], _mm512_maskz_load_pd(n1, w + 8)), x2 = _mm512_fmadd_pd(t, r[2], _mm512_maskz_load_pd(n2, w + 16)), x3 = _mm512_fmadd_pd(t, r[3], _mm512_maskz_load_pd(n3, w + 24));
      _mm512_store_pd(w, x0); _mm512_store_pd(w + 8, x1); _mm512_store_pd(w + 16, x2); _mm512_store_pd(w + 24, x3); }
    for (int z = 0; z < 4; z++) _mm512_store_pd(A[k] + 8 * z, r[z]);
  }
  alignas(64) double B[NH][NH];
  for (int k = 0; k < NH; k++) { double *o = B[p[k]]; for (int z = 0; z < 4; z++) _mm512_store_pd(o + 8 * z, _mm512_i64gather_pd(_mm512_loadu_si512(p + 8 * z), A[k], 8)); }
  memcpy(A, B, sizeof B);
  uint32_t seen = 0; int odd = 0; for (int k = 0; k < NH; k++) if (!(seen >> k & 1)) { int c = k, len = 0; while (!(seen >> c & 1)) { seen |= 1u << c; c = p[c]; len++; } odd ^= (len - 1) & 1; }
  if (odd) det = -det; ld = std::log(std::fabs(det)); sg = det < 0 ? -1 : 1;
}
template <> inline void inv32<double>(double A[NH][NH], double &ld, double &sg) { inv32d(A, ld, sg); }
static inline void packd(const double (*T)[N], u64 mr, u64 mc, double (*o)[NH]) {
  int of[9]; of[0] = 0; for (int z = 0; z < 8; z++) of[z + 1] = of[z] + __builtin_popcount((mc >> (8 * z)) & 0xff); alignas(64) double t[NH + 8];
  for (int a = 0; mr; a++) { int i = __builtin_ctzll(mr); mr &= mr - 1; const double *w = T[i];
    for (int z = 0; z < 8; z++) _mm512_storeu_pd(t + of[z], _mm512_maskz_compress_pd((__mmask8)(mc >> (8 * z)), _mm512_load_pd(w + 8 * z)));
    memcpy(o[a], t, sizeof(double) * NH); }
}
template <class R> static inline void lu32(R A[NH][NH], double &ld, double &sg) {
  double det = 1;
  for (int k = 0; k < NH; k++) {
    int p = k; R m = std::fabs(A[k][k]);
    for (int i = k + 1; i < NH; i++) { R t = std::fabs(A[i][k]); if (t > m) { m = t; p = i; } }
    if (p != k) { for (int c = 0; c < NH; c++) { R t = A[k][c]; A[k][c] = A[p][c]; A[p][c] = t; } det = -det; }
    R d = A[k][k]; det *= d; if (d == 0) { ld = -1e300; sg = 1; return; }
    R id = R(1) / d;
    for (int i = k + 1; i < NH; i++) { R x = A[i][k] * id; for (int c = (k + 1) & ~7; c < NH; c++) A[i][c] -= x * A[k][c]; }
  }
  ld = std::log(std::fabs(det)); sg = det < 0 ? -1 : 1;
}

struct Bond { uint8_t i, j; };
template <class R> struct Engine {
  int K = 0, np = 0, nimg = 0;
  vector<Comp<R>*> c;
  vector<int> off;                       // image offset per component
  vector<Bond> bonds; vector<double> J;  // 256 bonds
  int nbr[N][8];                         // neighbour list, 0-3 J1, 4-7 J2
  double Jn[8];
  int Hmax = 0;

  struct Walker { Img<R> *im; R *P; double scale; double tot; u64 up; };
  R *Pof(Walker &w, int gi) { return w.P + size_t(gi) * std::max(16, Hmax); }

  static inline u64 move(const uint8_t *pm, u64 up) { u64 m = 0; while (up) { int i = __builtin_ctzll(up); up &= up - 1; m |= 1ull << pm[i]; } return m; }

  // rows from the set bits of mr, columns from the set bits of mc
  static inline void pack(const R (*T)[N], u64 mr, u64 mc, R (*o)[NH]) {
    if constexpr (std::is_same<R, float>::value) {
      int n0 = __builtin_popcountll(mc & 0xffff), n1 = n0 + __builtin_popcountll(mc >> 16 & 0xffff), n2 = n1 + __builtin_popcountll(mc >> 32 & 0xffff); alignas(64) float t[NH + 16];
      for (int a = 0; mr; a++) { int i = __builtin_ctzll(mr); mr &= mr - 1; const float *w = T[i];
        _mm512_storeu_ps(t, _mm512_maskz_compress_ps(mc, _mm512_load_ps(w))); _mm512_storeu_ps(t + n0, _mm512_maskz_compress_ps(mc >> 16, _mm512_load_ps(w + 16))); _mm512_storeu_ps(t + n1, _mm512_maskz_compress_ps(mc >> 32, _mm512_load_ps(w + 32))); _mm512_storeu_ps(t + n2, _mm512_maskz_compress_ps(mc >> 48, _mm512_load_ps(w + 48)));
        memcpy(o[a], t, sizeof(float) * NH); }
    } else { int c[NH], n = 0; for (int i = 0; i < N; i++) if (mc >> i & 1) c[n++] = i; for (int a = 0; mr; a++) { int i = __builtin_ctzll(mr); mr &= mr - 1; for (int b = 0; b < NH; b++) o[a][b] = T[i][c[b]]; } }
  }
  static inline void packD(const DT (*T)[N], u64 mr, u64 mc, DT (*o)[NH]) { if constexpr (std::is_same<DT, double>::value) packd((const double(*)[N])T, mr, mc, (double(*)[NH])o); else Engine<float>::pack((const float(*)[N])T, mr, mc, (float(*)[NH])o); }
  // log amplitude, sign of one image; optionally fills the image
  template <bool full> void image(int k, int g, u64 up, Img<R> &I, R *P, double &la, double &sg) {
    Comp<R> &C = *c[k];
    const uint8_t *pm = &C.perm[g * N];
    u64 mu = move(pm, up), md = ~mu;
    int a = 0, b = 0;
    memset(I.pu, 255, N); memset(I.pd, 255, N); for (u64 m = mu; m; m &= m - 1) { int i = __builtin_ctzll(m); I.pu[i] = a; I.u[a++] = i; } for (u64 m = md; m; m &= m - 1) { int i = __builtin_ctzll(m); I.pd[i] = b; I.d[b++] = i; }
    packD(C.fd, mu, md, I.inv);
    double ld;
    if (full) inv32<DT>(I.inv, ld, sg); else lu32<DT>(I.inv, ld, sg);
    if (__builtin_popcountll(mu & 0xAAAAAAAAAAAAAAAAull) & 1) sg = -sg;
    la = ld;
    // Jastrow field: h = sum_j v_ij x_j
    alignas(64) R x[N]; for (int i = 0; i < N; i++) x[i] = (mu >> i & 1) ? 1 : -1;
    alignas(64) R h[N]; memset(h, 0, sizeof h);
    for (int j = 0; j < N; j++) { R s = x[j]; const R *vj = C.v[j]; for (int i = 0; i < N; i++) h[i] += s * vj[i]; }
    double jas = 0; for (int i = 0; i < N; i++) jas += x[i] * h[i];
    la += 0.5 * jas;
    if (full) memcpy(I.h, h, sizeof h);
    int H = C.H;
    if (H) {
      alignas(64) R th[2048]; memset(th, 0, sizeof(R) * H);
      for (int j = 0; j < N; j++) { R s = x[j]; const R *w = C.W + j * H; for (int m = 0; m < H; m++) th[m] += s * w[m]; }
      R lc = 0;
#pragma omp simd reduction(+ : lc)
      for (int m = 0; m < H; m++) { R t = std::fabs(th[m]); R e = std::exp(-2 * t); lc += t + std::log(1 + e); R p = 1 / (1 + e); P[m] = th[m] >= 0 ? p : 1 - p; }
      la += lc;
    }
  }
  void refresh(Walker &w) {
    vector<double> la(nimg), sg(nimg); double mx = -1e300;
    for (int k = 0; k < K; k++) for (int g = 0; g < c[k]->G; g++) { int q = off[k] + g; image<true>(k, g, w.up, w.im[q], Pof(w, q), la[q], sg[q]); mx = std::max(mx, la[q]); }
    w.scale = mx; w.tot = 0;
    for (int q = 0; q < nimg; q++) { w.im[q].amp = sg[q] * std::exp(la[q] - mx); w.tot += w.im[q].amp; }
  }
  // ratio for one exchange: up at i, down at j (sites of x). rat[q] per image
  double ratio(Walker &w, int i0, int j0, double *rat, DT (*vv)[NH], DT (*qq)[NH], double (*cc)[4], int Q0 = 0, int Q1 = 1 << 30) {
    double s = 0;
    for (int k = 0; k < K; k++) {
      Comp<R> &C = *c[k]; int H = C.H;
      for (int g = std::max(0, Q0 - off[k]); g < std::min(C.G, Q1 - off[k]); g++) {
        int qi = off[k] + g; Img<R> &I = w.im[qi]; const uint8_t *pm = &C.perm[g * N];
        int i = pm[i0], j = pm[j0], a = I.pu[i], b = I.pd[j];
        const DT *fj = C.fd[j], *fi = C.fd[i]; DT fij = fj[i]; DT *v = vv[qi], *q = qq[qi]; const DT *ib = I.inv[b];
        alignas(64) DT p[NH]; VT Q[NZ], V0[NZ], V1[NZ], V2[NZ], V3[NZ];
        for (int z = 0; z < NZ; z++) { V_(store)(p + VL * z, vgather(I.d + VL * z, fj)); Q[z] = V_(mask_mov)(vgather(I.u + VL * z, fi), (VM)((1u << a) >> (VL * z)), V_(set1)(fij)); V_(store)(q + VL * z, Q[z]); V0[z] = V1[z] = V2[z] = V3[z] = V_(setzero)(); }
        p[b] = fij;
        for (int t = 0; t < NH; t += 4) { VT x0 = V_(set1)(p[t]), x1 = V_(set1)(p[t + 1]), x2 = V_(set1)(p[t + 2]), x3 = V_(set1)(p[t + 3]); const DT *r0 = I.inv[t], *r1 = I.inv[t + 1], *r2 = I.inv[t + 2], *r3 = I.inv[t + 3];
          for (int z = 0; z < NZ; z++) { V0[z] = V_(fmadd)(x0, V_(load)(r0 + VL * z), V0[z]); V1[z] = V_(fmadd)(x1, V_(load)(r1 + VL * z), V1[z]); V2[z] = V_(fmadd)(x2, V_(load)(r2 + VL * z), V2[z]); V3[z] = V_(fmadd)(x3, V_(load)(r3 + VL * z), V3[z]); } }
        VT s1 = V_(setzero)(), s2 = s1; for (int z = 0; z < NZ; z++) { VT y = V_(add)(V_(add)(V0[z], V1[z]), V_(add)(V2[z], V3[z])); V_(store)(v + VL * z, y); s1 = V_(fmadd)(y, Q[z], s1); s2 = V_(fmadd)(V_(load)(ib + VL * z), Q[z], s2); }
        double vq = V_(reduce_add)(s1), cb = V_(reduce_add)(s2);
        double S = fij - vq, r = v[a], iba = ib[a]; double det = r * cb + iba * S;
        cc[qi][0] = r; cc[qi][1] = cb; cc[qi][2] = S; cc[qi][3] = det;
        double fac = std::exp(R(-2 * (I.h[i] - I.h[j]) - 4 * C.v[i][j]));
        if (H) {
          const R *Ei = C.E + i * H, *Eii = C.Ei + i * H, *Ej = C.E + j * H, *Eji = C.Ei + j * H, *P = Pof(w, qi);
          double pr;
          if constexpr (std::is_same<R, float>::value) { __m512 ac = _mm512_set1_ps(1), one = ac; for (int m = 0; m < H; m += 16) { __m512 p = _mm512_loadu_ps(P + m); __m512 x = _mm512_mul_ps(_mm512_mul_ps(p, _mm512_loadu_ps(Eii + m)), _mm512_loadu_ps(Ej + m)); x = _mm512_fmadd_ps(_mm512_mul_ps(_mm512_sub_ps(one, p), _mm512_loadu_ps(Ei + m)), _mm512_loadu_ps(Eji + m), x); ac = _mm512_mul_ps(ac, x); } pr = _mm512_reduce_mul_ps(ac); }
          else { pr = 1; for (int m = 0; m < H; m++) pr *= P[m] * Eii[m] * Ej[m] + (1 - P[m]) * Ei[m] * Eji[m]; }
          fac *= pr;
        }
        rat[qi] = -det * fac; s += rat[qi] * I.amp;
      }
    }
    return s;
  }
  void accept(Walker &w, int i0, int j0, const double *rat, double s, DT (*vv)[NH], DT (*qq)[NH], double (*cc)[4]) {
    const u64 nup = w.up ^ ((1ull << i0) | (1ull << j0)); double stot = 0;
    for (int k = 0; k < K; k++) {
      Comp<R> &C = *c[k]; int H = C.H;
      for (int g = 0; g < C.G; g++) {
        int qi = off[k] + g; Img<R> &I = w.im[qi]; const uint8_t *pm = &C.perm[g * N];
        int i = pm[i0], j = pm[j0], a = I.pu[i], b = I.pd[j];
        double r = cc[qi][0], cb = cc[qi][1], S = cc[qi][2], det = cc[qi][3];
        if (!(std::fabs(det) > DLO && std::fabs(det) < DHI)) { double la, sg; image<true>(k, g, nup, I, Pof(w, qi), la, sg); I.amp = sg * std::exp(la - w.scale); stot += I.amp; continue; }
        DT *v = vv[qi], *q = qq[qi]; alignas(64) DT x1[NH], x2[NH], ib[NH], ca[NH], wv[NH];
        double iba = I.inv[b][a]; memcpy(ib, I.inv[b], sizeof ib);
        for (int t = 0; t < NH; t++) { const DT *it = I.inv[t]; ca[t] = it[a]; VT y = V_(setzero)(); for (int z = 0; z < NZ; z++) y = V_(fmadd)(V_(load)(it + VL * z), V_(load)(q + VL * z), y); wv[t] = V_(reduce_add)(y); }
        wv[b] -= 1; v[a] -= 1;
        DT c1 = cb / det, c2 = S / det, c3 = -iba / det, c4 = r / det;
        for (int t = 0; t < NH; t++) { x1[t] = c1 * v[t] + c2 * ib[t]; x2[t] = c3 * v[t] + c4 * ib[t]; }
        for (int t = 0; t < NH; t++) { DT p1 = ca[t], p2 = wv[t]; DT *it = I.inv[t]; for (int y = 0; y < NH; y++) it[y] -= p1 * x1[y] + p2 * x2[y]; }
        I.u[a] = j; I.d[b] = i; I.pu[j] = a; I.pd[i] = b; I.pu[i] = 255; I.pd[j] = 255;
        const R *vi = C.v[i], *vj = C.v[j]; for (int t = 0; t < N; t++) I.h[t] += 2 * (vj[t] - vi[t]);
        if (H) {
          const R *Ei = C.E + i * H, *Eii = C.Ei + i * H, *Ej = C.E + j * H, *Eji = C.Ei + j * H; R *P = Pof(w, qi);
          for (int m = 0; m < H; m++) { R x = P[m] * Eii[m] * Ej[m], y = (1 - P[m]) * Ei[m] * Eji[m]; P[m] = x / (x + y); }
        }
        I.amp *= rat[qi]; stot += I.amp;
      }
    }
    w.tot = stot; w.up = nup;
    double m = 0; for (int q = 0; q < nimg; q++) m = std::max(m, std::fabs(w.im[q].amp));
    if (m > 1e30 || m < 1e-30) { for (int q = 0; q < nimg; q++) w.im[q].amp /= m; w.tot /= m; w.scale += std::log(m); }
  }
  // the part of accept() for images Q0..Q1; returns their new sum and does not touch the shared fields
  double accept_part(Walker &w, int i0, int j0, u64 nup, double scale, const double *rat, DT (*vv)[NH], DT (*qq)[NH], double (*cc)[4], int Q0, int Q1) {
    double stot = 0;
    for (int k = 0; k < K; k++) {
      Comp<R> &C = *c[k]; int H = C.H;
      for (int g = std::max(0, Q0 - off[k]); g < std::min(C.G, Q1 - off[k]); g++) {
        int qi = off[k] + g; Img<R> &I = w.im[qi]; const uint8_t *pm = &C.perm[g * N];
        int i = pm[i0], j = pm[j0], a = I.pu[i], b = I.pd[j];
        double r = cc[qi][0], cb = cc[qi][1], S = cc[qi][2], det = cc[qi][3];
        if (!(std::fabs(det) > DLO && std::fabs(det) < DHI)) { double la, sg; image<true>(k, g, nup, I, Pof(w, qi), la, sg); I.amp = sg * std::exp(la - scale); stot += I.amp; continue; }
        DT *v = vv[qi], *q = qq[qi]; alignas(64) DT x1[NH], x2[NH], ib[NH], ca[NH], wv[NH];
        double iba = I.inv[b][a]; memcpy(ib, I.inv[b], sizeof ib);
        for (int t = 0; t < NH; t++) { const DT *it = I.inv[t]; ca[t] = it[a]; VT y = V_(setzero)(); for (int z = 0; z < NZ; z++) y = V_(fmadd)(V_(load)(it + VL * z), V_(load)(q + VL * z), y); wv[t] = V_(reduce_add)(y); }
        wv[b] -= 1; v[a] -= 1;
        DT c1 = cb / det, c2 = S / det, c3 = -iba / det, c4 = r / det;
        for (int t = 0; t < NH; t++) { x1[t] = c1 * v[t] + c2 * ib[t]; x2[t] = c3 * v[t] + c4 * ib[t]; }
        for (int t = 0; t < NH; t++) { DT p1 = ca[t], p2 = wv[t]; DT *it = I.inv[t]; for (int y = 0; y < NH; y++) it[y] -= p1 * x1[y] + p2 * x2[y]; }
        I.u[a] = j; I.d[b] = i; I.pu[j] = a; I.pd[i] = b; I.pu[i] = 255; I.pd[j] = 255;
        const R *vi = C.v[i], *vj = C.v[j]; for (int t = 0; t < N; t++) I.h[t] += 2 * (vj[t] - vi[t]);
        if (H) {
          const R *Ei = C.E + i * H, *Eii = C.Ei + i * H, *Ej = C.E + j * H, *Eji = C.Ei + j * H; R *P = Pof(w, qi);
          for (int m = 0; m < H; m++) { R x = P[m] * Eii[m] * Ej[m], y = (1 - P[m]) * Ei[m] * Eji[m]; P[m] = x / (x + y); }
        }
        I.amp *= rat[qi]; stot += I.amp;
      }
    }
    return stot;
  }
  // local energy of a freshly refreshed walker (inverse in sorted order not needed). ratios per bond optional
  double eloc(Walker &w, double *rb /*[256]*/) {
    const int nb = bonds.size(); memset(rb, 0, sizeof(double) * nb);
    double diag = 0; int na = 0; static thread_local int bi[256], ii[256], jj[256];
    for (int b = 0; b < nb; b++) { int i = bonds[b].i, j = bonds[b].j; int si = w.up >> i & 1, sj = w.up >> j & 1; if (si == sj) diag += J[b]; else { diag -= J[b]; bi[na] = b; ii[na] = si ? i : j; jj[na] = si ? j : i; na++; } }
    // group by up site
    static thread_local int ord[256]; for (int t = 0; t < na; t++) ord[t] = t; 
    std::sort(ord, ord + na, [&](int p, int q) { return ii[p] < ii[q]; });
    for (int k = 0; k < K; k++) {
      Comp<R> &C = *c[k]; int H = C.H;
      for (int g = 0; g < C.G; g++) {
        int qi = off[k] + g; Img<R> &I = w.im[qi]; const uint8_t *pm = &C.perm[g * N]; const R *P = Pof(w, qi);
        if (I.amp == 0) continue;
        alignas(64) R Fuu[NH][NH], V[NH][NH], iv[NH][NH], Fdd[NH][NH]; alignas(64) R eu[N], ed[N]; uint8_t ru[N], rd[N];
        u64 mu = move(pm, w.up), md = ~mu; alignas(64) int32_t cu[NH], cd[NH];
        { u64 m = mu; for (int t = 0; t < NH; t++) { int i = __builtin_ctzll(m); m &= m - 1; ru[i] = t; cu[t] = I.pu[i]; } m = md; for (int t = 0; t < NH; t++) { int i = __builtin_ctzll(m); m &= m - 1; rd[i] = t; cd[t] = I.pd[i]; } }
        if constexpr (std::is_same<R, float>::value) {
          __m512i c0 = _mm512_load_si512(cu), c1 = _mm512_load_si512(cu + 16);
          for (int t = 0; t < NH; t++) { const double *r = (const double *)I.inv[cd[t]];
            __m512 l = _mm512_insertf32x8(_mm512_castps256_ps512(_mm512_cvtpd_ps(_mm512_load_pd(r))), _mm512_cvtpd_ps(_mm512_load_pd(r + 8)), 1), h = _mm512_insertf32x8(_mm512_castps256_ps512(_mm512_cvtpd_ps(_mm512_load_pd(r + 16))), _mm512_cvtpd_ps(_mm512_load_pd(r + 24)), 1);
            _mm512_store_ps(iv[t], _mm512_permutex2var_ps(l, c0, h)); _mm512_store_ps(iv[t] + 16, _mm512_permutex2var_ps(l, c1, h)); }
        } else for (int t = 0; t < NH; t++) for (int y = 0; y < NH; y++) iv[t][y] = I.inv[cd[t]][cu[y]];
        pack(C.f, mu, mu, Fuu); pack(C.f, md, md, Fdd);
        for (int b = 0; b < NH; b++) {
          const R *row = Fdd[b]; R *o = V[b]; for (int t = 0; t < NH; t++) o[t] = 0;
          for (int y = 0; y < NH; y += 4) { R x0 = row[y], x1 = row[y + 1], x2 = row[y + 2], x3 = row[y + 3]; const R *r0 = iv[y], *r1 = iv[y + 1], *r2 = iv[y + 2], *r3 = iv[y + 3];
            for (int t = 0; t < NH; t++) o[t] += x0 * r0[t] + x1 * r1[t] + x2 * r2[t] + x3 * r3[t]; }
        }
#pragma omp simd
        for (int t = 0; t < N; t++) { eu[t] = std::exp(-2 * I.h[t]); ed[t] = std::exp(2 * I.h[t]); }
        alignas(64) R PI[2048], QI[2048]; int last = -1;
        for (int z = 0; z < na; z++) {
          int t = ord[z]; int i = pm[ii[t]], j = pm[jj[t]], a = ru[i], b = rd[j];
          const R *q = Fuu[a], *vb = V[b], *ib = iv[b]; R vq = 0, cb = 0;
          if constexpr (std::is_same<R, float>::value) { __m512 q0 = _mm512_load_ps(q), q1 = _mm512_load_ps(q + 16); vq = _mm512_reduce_add_ps(_mm512_fmadd_ps(_mm512_load_ps(vb), q0, _mm512_mul_ps(_mm512_load_ps(vb + 16), q1))); cb = _mm512_reduce_add_ps(_mm512_fmadd_ps(_mm512_load_ps(ib), q0, _mm512_mul_ps(_mm512_load_ps(ib + 16), q1))); }
          else for (int y = 0; y < NH; y++) { vq += vb[y] * q[y]; cb += ib[y] * q[y]; }
          double det = double(vb[a]) * cb + double(ib[a]) * (C.f[i][j] - vq);
          double fac = double(eu[i]) * ed[j] * C.ev[i][j];
          if (H) {
            if (i != last) { last = i; const R *Ei = C.E + i * H, *Eii = C.Ei + i * H; for (int m = 0; m < H; m++) { PI[m] = P[m] * Eii[m]; QI[m] = (1 - P[m]) * Ei[m]; } }
            const R *Ej = C.E + j * H, *Eji = C.Ei + j * H; double pr;
            if constexpr (std::is_same<R, float>::value) { __m512 ac = _mm512_set1_ps(1); for (int m = 0; m < H; m += 16) ac = _mm512_mul_ps(ac, _mm512_fmadd_ps(_mm512_load_ps(PI + m), _mm512_loadu_ps(Ej + m), _mm512_mul_ps(_mm512_load_ps(QI + m), _mm512_loadu_ps(Eji + m)))); pr = _mm512_reduce_mul_ps(ac); }
            else { pr = 1; for (int m = 0; m < H; m++) pr *= PI[m] * Ej[m] + QI[m] * Eji[m]; }
            fac *= pr;
          }
          rb[bi[t]] -= I.amp * det * fac;
        }
      }
    }
    double off_ = 0; for (int t = 0; t < na; t++) { rb[bi[t]] /= w.tot; off_ += 2 * J[bi[t]] * rb[bi[t]]; }
    return diag + off_;
  }
  void grad(Walker &w, float *O) {
    memset(O, 0, sizeof(float) * np);
    static thread_local vector<R> buf; 
    for (int k = 0; k < K; k++) {
      Comp<R> &C = *c[k]; int H = C.H; buf.assign(N * N * 2 + N * H + 64, 0);
      R *Gf = buf.data(), *Gv = Gf + N * N, *Gw = Gv + N * N;
      for (int g = 0; g < C.G; g++) {
        int qi = off[k] + g; Img<R> &I = w.im[qi]; R wt = I.amp / w.tot; if (wt == 0) continue;
        alignas(64) R x[N]; for (int i = 0; i < N; i++) x[i] = I.pu[i] != 255 ? 1 : -1;
        for (int b = 0; b < NH; b++) { R *o = Gf + N * I.d[b]; const DT *r = I.inv[b]; for (int a = 0; a < NH; a++) o[I.u[a]] += wt * R(r[a]); }
        for (int i = 0; i < N; i++) { R y = R(0.5) * wt * x[i]; R *o = Gv + N * i; for (int j = 0; j < N; j++) o[j] += y * x[j]; }
        if (H) { const R *P = Pof(w, qi); alignas(64) R t[2048]; for (int m = 0; m < H; m++) t[m] = wt * (2 * P[m] - 1);
          for (int i = 0; i < N; i++) { R *o = Gw + size_t(i) * H; if (x[i] > 0) for (int m = 0; m < H; m++) o[m] += t[m]; else for (int m = 0; m < H; m++) o[m] -= t[m]; } }
      }
      const int *mf = C.mf.data(), *mv = C.mv.data();
      for (int z = 0; z < N * N; z++) { if (mf[z] >= 0) O[mf[z]] += Gf[z]; if (mv[z] >= 0) O[mv[z]] += Gv[z]; }
      if (H) { const int *mw = C.mw.data(); for (int z = 0; z < N * H; z++) if (mw[z] >= 0) O[mw[z]] += Gw[z]; }
    }
  }
  Walker make() { Walker w; w.im = (Img<R> *)aligned_alloc(64, sizeof(Img<R>) * nimg); w.P = (R *)aligned_alloc(64, sizeof(R) * std::max(16, Hmax) * nimg); return w; }
  void drop(Walker &w) { free(w.im); free(w.P); }
};
typedef Engine<float> EF; 
typedef Engine<double> ED;

template <class R> static Engine<R> *mk(int K, const int *G, const int *H, const uint8_t *perms, const double *J12) {
  auto *e = new Engine<R>; e->K = K; int o = 0;
  for (int k = 0; k < K; k++) { auto *c = (Comp<R> *)aligned_alloc(64, (sizeof(Comp<R>) + 63) / 64 * 64); new (c) Comp<R>; c->G = G[k]; c->alloc(H[k]); c->perm.assign(perms, perms + G[k] * N); perms += G[k] * N; e->c.push_back(c); e->off.push_back(o); o += G[k]; e->Hmax = std::max(e->Hmax, H[k]); }
  e->nimg = o; const int L = 8;
  for (int x = 0; x < L; x++) for (int y = 0; y < L; y++) { int i = x * L + y; auto s = [&](int a, int b) { return ((x + a + L) % L) * L + (y + b + L) % L; };
    int nb[4] = {s(1, 0), s(0, 1), s(1, 1), s(1, -1)};
    for (int t = 0; t < 4; t++) { e->bonds.push_back({(uint8_t)i, (uint8_t)nb[t]}); e->J.push_back(J12[t / 2]); } }
  return e;
}
template <class R> static void setc(Engine<R> *e, int k, const double *f, const double *v, const double *W) {
  Comp<R> &C = *e->c[k];
  for (int i = 0; i < N; i++) for (int j = 0; j < N; j++) { C.f[i][j] = C.fd[i][j] = i == j ? 0 : f[i * N + j]; C.v[i][j] = i == j ? 0 : v[i * N + j]; C.ev[i][j] = std::exp(-4 * (i == j ? 0 : v[i * N + j])); }
  for (int i = 0; i < N; i++) for (int m = 0; m < C.H; m++) { double w = W[m * N + i]; C.W[i * C.H + m] = w; C.E[i * C.H + m] = std::exp(2 * w); C.Ei[i * C.H + m] = std::exp(-2 * w); }
}
extern "C" {
void *eng_new(int K, const int *G, const int *H, const uint8_t *perms, const double *J12) { return mk<float>(K, G, H, perms, J12); }
void *engd_new(int K, const int *G, const int *H, const uint8_t *perms, const double *J12) { return mk<double>(K, G, H, perms, J12); }
void eng_set(void *p, int k, const double *f, const double *v, const double *W) { setc<float>((EF *)p, k, f, v, W); }
void engd_set(void *p, int k, const double *f, const double *v, const double *W) { setc<double>((ED *)p, k, f, v, W); }
void eng_maps(void *p, int np, int k, const int *mf, const int *mv, const int *mw /*[H][64]*/) {
  EF *e = (EF *)p; e->np = np; auto &C = *e->c[k]; C.mf.assign(mf, mf + N * N); C.mv.assign(mv, mv + N * N); C.mw.resize(N * C.H);
  for (int i = 0; i < N; i++) for (int m = 0; m < C.H; m++) C.mw[i * C.H + m] = mw[m * N + i];
}
// nw walkers, each: ntherm proposals, then nmeas times (nprop proposals, measure)
void eng_run(void *p, int nw, u64 *conf, u64 *seed, int ntherm, int nmeas, int nprop, double *El, double *lp, float *O, u64 *xs, double *acc) {
  EF *e = (EF *)p; double na = 0, nt = 0;
#pragma omp parallel reduction(+ : na, nt)
  {
    auto w = e->make(); vector<double> rat(e->nimg); double rb[256];
    auto *vv = (DT(*)[NH])aligned_alloc(64, sizeof(DT) * NH * e->nimg); auto *qq = (DT(*)[NH])aligned_alloc(64, sizeof(DT) * NH * e->nimg);
    auto *cc = (double(*)[4])aligned_alloc(64, sizeof(double) * 4 * std::max(2, e->nimg));
#pragma omp for schedule(dynamic, 1)
    for (int iw = 0; iw < nw; iw++) {
      w.up = conf[iw]; Rng rg{seed[iw]}; e->refresh(w); int since = 0;
      for (int im = 0; im < nmeas; im++) {
        int todo = nprop + (im == 0 ? ntherm : 0);
        for (int t = 0; t < todo; t++) {
          u64 z = rg.next(); auto &b = e->bonds[z & 255]; int i = b.i, j = b.j; nt++;
          if (((w.up >> i) ^ (w.up >> j) ^ 1) & 1) continue;
          if (!(w.up >> i & 1)) std::swap(i, j);
          double s = e->ratio(w, i, j, rat.data(), vv, qq, cc); double r = s / w.tot;
          if (r * r > rg.uni()) { e->accept(w, i, j, rat.data(), s, vv, qq, cc); na++; if (++since == REFRESH) { e->refresh(w); since = 0; } }
        }
        long q = long(iw) * nmeas + im;
        El[q] = e->eloc(w, rb); if (lp) lp[q] = w.scale + std::log(std::fabs(w.tot)); if (O) e->grad(w, O + q * e->np); if (xs) xs[q] = w.up;
      }
      conf[iw] = w.up; seed[iw] = rg.s;
    }
    e->drop(w); free(vv); free(qq); free(cc);
  }
  acc[0] = na / nt;
}
void eng_eval(void *p, int n, const u64 *conf, double *El, double *la, double *sg, float *O) {
  EF *e = (EF *)p;
#pragma omp parallel
  { auto w = e->make(); double rb[256];
#pragma omp for schedule(dynamic, 1)
    for (int q = 0; q < n; q++) { w.up = conf[q]; e->refresh(w); la[q] = w.scale + std::log(std::fabs(w.tot)); sg[q] = w.tot < 0 ? -1 : 1; if (El) El[q] = e->eloc(w, rb); if (O) e->grad(w, O + size_t(q) * e->np); }
    e->drop(w); }
}
void engd_eval(void *p, int n, const u64 *conf, double *El, double *la, double *sg) {
  ED *e = (ED *)p;
#pragma omp parallel
  { auto w = e->make(); double rb[256];
#pragma omp for schedule(dynamic, 1)
    for (int q = 0; q < n; q++) { w.up = conf[q]; e->refresh(w); la[q] = w.scale + std::log(std::fabs(w.tot)); sg[q] = w.tot < 0 ? -1 : 1; if (El) El[q] = e->eloc(w, rb); }
    e->drop(w); }
}
}
extern "C" double eng_testupd(void *p, u64 conf, u64 seed, int n) {
  EF *e = (EF *)p; auto w = e->make(); auto w2 = e->make(); w.up = conf; Rng rg{seed}; e->refresh(w); double worst = 0; vector<double> rat(e->nimg);
  auto *vv = (DT(*)[NH])aligned_alloc(64, sizeof(DT) * NH * e->nimg); auto *qq = (DT(*)[NH])aligned_alloc(64, sizeof(DT) * NH * e->nimg); auto *cc = (double(*)[4])aligned_alloc(64, sizeof(double) * 4 * std::max(2, e->nimg));
  int na = 0;
  while (na < n) { auto &b = e->bonds[rg.next() & 255]; int i = b.i, j = b.j; if (((w.up >> i) ^ (w.up >> j) ^ 1) & 1) continue; if (!(w.up >> i & 1)) std::swap(i, j);
    double s = e->ratio(w, i, j, rat.data(), vv, qq, cc); double r = s / w.tot; if (r * r > rg.uni()) { e->accept(w, i, j, rat.data(), s, vv, qq, cc); na++; w2.up = w.up; e->refresh(w2); worst = std::max(worst, std::fabs(std::log(std::fabs(w.tot)) + w.scale - std::log(std::fabs(w2.tot)) - w2.scale)); if (w.tot * w2.tot < 0) worst += 100; } }
  e->drop(w); e->drop(w2); return worst; }

#include <x86intrin.h>
extern "C" void eng_prof(void *p, u64 conf, int n, double *out) {
  EF *e = (EF *)p; auto w = e->make(); w.up = conf; double rb[256]; vector<float> O(e->np); vector<double> rat(e->nimg);
  auto *vv = (DT(*)[NH])aligned_alloc(64, sizeof(DT) * NH * e->nimg); auto *qq = (DT(*)[NH])aligned_alloc(64, sizeof(DT) * NH * e->nimg); auto *cc = (double(*)[4])aligned_alloc(64, sizeof(double) * 4 * std::max(2, e->nimg));
  double t0 = omp_get_wtime(); for (int q = 0; q < n; q++) e->refresh(w); double t1 = omp_get_wtime(); double z = 0; for (int q = 0; q < n; q++) z += e->eloc(w, rb); double t2 = omp_get_wtime(); for (int q = 0; q < n; q++) e->grad(w, O.data()); double t3 = omp_get_wtime();
  Rng rg{5}; int cnt = 0; double ta = 0, tr = 0; int nr = 0, nacc = 0;
  while (cnt < 40 * n) { auto &b = e->bonds[rg.next() & 255]; cnt++; int i = b.i, j = b.j; if (((w.up >> i) ^ (w.up >> j) ^ 1) & 1) continue; if (!(w.up >> i & 1)) std::swap(i, j);
    double a0 = omp_get_wtime(); double s = e->ratio(w, i, j, rat.data(), vv, qq, cc); double a1 = omp_get_wtime(); tr += a1 - a0; nr++; double r = s / w.tot; if (r * r > rg.uni()) { e->accept(w, i, j, rat.data(), s, vv, qq, cc); nacc++; ta += omp_get_wtime() - a1; } }
  double im = 1e6 / e->nimg; out[0] = (t1 - t0) / n * im; out[1] = (t2 - t1) / n * im; out[2] = (t3 - t2) / n * im; out[3] = tr / nr * im; out[4] = ta / nacc * im; out[5] = z; e->drop(w); }
extern "C" void eng_amps(void *p, int n, const u64 *conf, double *A) { EF *e = (EF *)p; auto w = e->make(); for (int q = 0; q < n; q++) { w.up = conf[q]; e->refresh(w); for (int z = 0; z < e->nimg; z++) A[size_t(q) * e->nimg + z] = w.im[z].amp / w.tot; } e->drop(w); }
// Fast single-precision evaluation of a state with many images; samples proposed by a small state (delayed acceptance).
static inline __m128 reduce2(__m512 x, __m512 y) {
  __m512 t = _mm512_add_ps(_mm512_unpacklo_ps(x, y), _mm512_unpackhi_ps(x, y)); t = _mm512_add_ps(t, _mm512_permute_ps(t, 0x4E));
  __m256 h = _mm256_add_ps(_mm512_castps512_ps256(t), _mm512_extractf32x8_ps(t, 1)); return _mm_add_ps(_mm256_castps256_ps128(h), _mm256_extractf128_ps(h, 1));
}
static const double PK = 0.3, DS = 0.15;  // DS: weight of the node-free part of the proposal density
static double dens(EF::Walker &w, int n) { double t = 0, a = 0; for (int q = 0; q < n; q++) { t += w.im[q].amp; a += std::fabs(w.im[q].amp); } return t * t + DS * a * a; }
struct Big {
  EF *e; vector<vector<float>> W0; vector<vector<float>> v0;  // sums over sites
  void prep() { W0.resize(e->K); v0.resize(e->K); for (int k = 0; k < e->K; k++) { auto &C = *e->c[k]; W0[k].assign(C.H + 16, 0); v0[k].assign(N, 0); for (int i = 0; i < N; i++) { for (int m = 0; m < C.H; m++) W0[k][m] += C.W[i * C.H + m]; for (int j = 0; j < N; j++) v0[k][j] += C.v[i][j]; } } }
  // evaluates x: log|psi|, sign, local energy, gradient. ref: guess of log|psi|; eps: images below eps * exp(ref) are left out of e and O
  template <bool hard = false> void eval(u64 up, double ref, double eps, double &lp, double &sgn, double &El, float *O, int &kept, EF::Walker *wk = nullptr, int Q0 = 0, int Q1 = 1 << 30, double *part = nullptr /* returns off and totk instead of El */) {
    const int nb = e->bonds.size(); alignas(64) double rb[256]; memset(rb, 0, sizeof rb); double diag = 0; int na = 0; int bi[256], ii[256], jj[256];
    for (int b = 0; b < nb; b++) { int i = e->bonds[b].i, j = e->bonds[b].j; int si = up >> i & 1, sj = up >> j & 1; if (si == sj) diag += e->J[b]; else { diag -= e->J[b]; bi[na] = b; ii[na] = si ? i : j; jj[na] = si ? j : i; na++; } }
    int cnt[N + 1] = {0}, ord[256]; for (int t = 0; t < na; t++) cnt[ii[t] + 1]++; for (int i = 0; i < N; i++) cnt[i + 1] += cnt[i]; for (int t = 0; t < na; t++) ord[cnt[ii[t]]++] = t;
    double tot = 0, totk = 0; kept = 0; static thread_local vector<float> buf;
    if (O) memset(O, 0, sizeof(float) * e->np);
    for (int k = 0; k < e->K; k++) {
      Comp<float> &C = *e->c[k]; const int H = C.H, H16 = H / 16, NC = H16 + 4;
      size_t need = N * N + N * NC * 16 + 32; if (O) { buf.assign(need, 0); }
      float *Gf = nullptr, *Gw = nullptr; if (O) { Gf = (float *)(((uintptr_t)buf.data() + 63) & ~63ull); Gw = Gf + N * N; }
      alignas(64) float bx[8][N], bt[8][1024 + 64]; int nbuf = 0;
      auto flush = [&]() { if (!nbuf) return; for (int q = nbuf; q < 8; q++) { memset(bx[q], 0, sizeof bx[q]); memset(bt[q], 0, sizeof(float) * NC * 16); }
        for (int i = 0; i < N; i++) { float *o = Gw + size_t(i) * NC * 16; int c = 0; __m512 X[8]; for (int q = 0; q < 8; q++) X[q] = _mm512_set1_ps(bx[q][i]);
          for (; c + 4 <= NC; c += 4) { __m512 a0 = _mm512_load_ps(o + c * 16), a1 = _mm512_load_ps(o + c * 16 + 16), a2 = _mm512_load_ps(o + c * 16 + 32), a3 = _mm512_load_ps(o + c * 16 + 48);
            for (int q = 0; q < 8; q++) { const float *t = bt[q] + c * 16; a0 = _mm512_fmadd_ps(X[q], _mm512_load_ps(t), a0); a1 = _mm512_fmadd_ps(X[q], _mm512_load_ps(t + 16), a1); a2 = _mm512_fmadd_ps(X[q], _mm512_load_ps(t + 32), a2); a3 = _mm512_fmadd_ps(X[q], _mm512_load_ps(t + 48), a3); }
            _mm512_store_ps(o + c * 16, a0); _mm512_store_ps(o + c * 16 + 16, a1); _mm512_store_ps(o + c * 16 + 32, a2); _mm512_store_ps(o + c * 16 + 48, a3); }
          for (; c < NC; c++) { __m512 a = _mm512_load_ps(o + c * 16); for (int q = 0; q < 8; q++) a = _mm512_fmadd_ps(X[q], _mm512_load_ps(bt[q] + c * 16), a); _mm512_store_ps(o + c * 16, a); } }
        nbuf = 0; };
      for (int g = std::max(0, Q0 - e->off[k]); g < std::min(C.G, Q1 - e->off[k]); g++) {
        const uint8_t *pm = &C.perm[g * N]; u64 mu = e->move(pm, up), md = ~mu;
        alignas(64) float iv[NH][NH], Fuu[NH][NH], Fdd[NH][NH], V[NH][NH], h[N], P[1024], eu[N], ed[N], PI[1024], QI[1024]; uint8_t ru[N], rd[N]; double ld, sg;
        double A; int qi = e->off[k] + g; const float *Pw = nullptr;
        if (wk) { A = wk->im[qi].amp / wk->tot; tot += A;
          if (std::fabs(A) < eps) { u64 z = up ^ (u64(g + 1000 * k + 1) * 0x9E3779B97F4A7C15ull); z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ull; z = (z ^ (z >> 27)) * 0x94D049BB133111EBull; z ^= z >> 31; if ((z >> 11) * 0x1.0p-53 >= PK) continue; A *= 1 / PK; }
          totk += A; kept++; Img<float> &I = wk->im[qi]; alignas(64) int32_t cu[NH], cd[NH];
          { u64 m = mu; for (int t = 0; t < NH; t++) { int i = __builtin_ctzll(m); m &= m - 1; ru[i] = t; cu[t] = I.pu[i]; } m = md; for (int t = 0; t < NH; t++) { int i = __builtin_ctzll(m); m &= m - 1; rd[i] = t; cd[t] = I.pd[i]; } }
          __m512i c0 = _mm512_load_si512(cu), c1 = _mm512_load_si512(cu + 16);
          for (int t = 0; t < NH; t++) { __m512 l, hq;
            if constexpr (std::is_same<DT, float>::value) { const float *r = (const float *)I.inv[cd[t]]; l = _mm512_load_ps(r); hq = _mm512_load_ps(r + 16); }
            else { const double *r = (const double *)I.inv[cd[t]]; l = _mm512_insertf32x8(_mm512_castps256_ps512(_mm512_cvtpd_ps(_mm512_load_pd(r))), _mm512_cvtpd_ps(_mm512_load_pd(r + 8)), 1); hq = _mm512_insertf32x8(_mm512_castps256_ps512(_mm512_cvtpd_ps(_mm512_load_pd(r + 16))), _mm512_cvtpd_ps(_mm512_load_pd(r + 24)), 1); }
            _mm512_store_ps(iv[t], _mm512_permutex2var_ps(l, c0, hq)); _mm512_store_ps(iv[t] + 16, _mm512_permutex2var_ps(l, c1, hq)); }
          memcpy(h, I.h, sizeof h); memcpy(P, e->Pof(*wk, qi), sizeof(float) * H);
        } else {
        EF::pack(C.f, mu, md, iv); inv32f(iv, ld, sg); if (__builtin_popcountll(mu & 0xAAAAAAAAAAAAAAAAull) & 1) sg = -sg;
        __m512 hh[4] = {_mm512_setzero_ps(), _mm512_setzero_ps(), _mm512_setzero_ps(), _mm512_setzero_ps()}; for (int m = 0; m < H; m++) P[m] = 0;
        { u64 m = mu; for (int t = 0; t < NH; t++) { int i = __builtin_ctzll(m); m &= m - 1; ru[i] = t; for (int z = 0; z < 4; z++) hh[z] = _mm512_add_ps(hh[z], _mm512_load_ps(C.v[i] + 16 * z)); const float *w = C.W + i * H; for (int c = 0; c < H; c += 16) _mm512_store_ps(P + c, _mm512_add_ps(_mm512_load_ps(P + c), _mm512_loadu_ps(w + c))); }
          m = md; for (int t = 0; t < NH; t++) { int i = __builtin_ctzll(m); m &= m - 1; rd[i] = t; } }
        const float *vs = v0[k].data(), *ws = W0[k].data(); for (int z = 0; z < 4; z++) _mm512_store_ps(h + 16 * z, _mm512_fmsub_ps(_mm512_set1_ps(2), hh[z], _mm512_loadu_ps(vs + 16 * z)));
        float jas = 0, lc = 0; for (int z = 0; z < 4; z++) { __m512 y = _mm512_load_ps(h + 16 * z); jas += _mm512_reduce_add_ps(_mm512_mask_sub_ps(y, (__mmask16)(md >> (16 * z)), _mm512_setzero_ps(), y)); }
#pragma omp simd reduction(+ : lc)
        for (int m = 0; m < H; m++) { float th = 2 * P[m] - ws[m]; float t = std::fabs(th), x = std::exp(-2 * t); lc += t + std::log(1 + x); float p = 1 / (1 + x); P[m] = th >= 0 ? p : 1 - p; }
        A = sg * std::exp(ld + 0.5 * jas + lc - ref); tot += A;
        if (std::fabs(A) < eps) { if (hard) continue; u64 z = up ^ (u64(g + 1000 * k + 1) * 0x9E3779B97F4A7C15ull); z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ull; z = (z ^ (z >> 27)) * 0x94D049BB133111EBull; z ^= z >> 31; if ((z >> 11) * 0x1.0p-53 >= PK) continue; A *= 1 / PK; }  // keep a random part with a larger weight: no bias
        totk += A; kept++; }
        EF::pack(C.f, mu, mu, Fuu); EF::pack(C.f, md, md, Fdd);
        for (int b = 0; b < NH; b += 4) { __m512 a00 = _mm512_setzero_ps(), a01 = a00, a10 = a00, a11 = a00, a20 = a00, a21 = a00, a30 = a00, a31 = a00;
          for (int y = 0; y < NH; y++) { __m512 r0 = _mm512_load_ps(iv[y]), r1 = _mm512_load_ps(iv[y] + 16), x = _mm512_set1_ps(Fdd[b][y]); a00 = _mm512_fmadd_ps(x, r0, a00); a01 = _mm512_fmadd_ps(x, r1, a01); x = _mm512_set1_ps(Fdd[b + 1][y]); a10 = _mm512_fmadd_ps(x, r0, a10); a11 = _mm512_fmadd_ps(x, r1, a11);
            x = _mm512_set1_ps(Fdd[b + 2][y]); a20 = _mm512_fmadd_ps(x, r0, a20); a21 = _mm512_fmadd_ps(x, r1, a21); x = _mm512_set1_ps(Fdd[b + 3][y]); a30 = _mm512_fmadd_ps(x, r0, a30); a31 = _mm512_fmadd_ps(x, r1, a31); }
          _mm512_store_ps(V[b], a00); _mm512_store_ps(V[b] + 16, a01); _mm512_store_ps(V[b + 1], a10); _mm512_store_ps(V[b + 1] + 16, a11); _mm512_store_ps(V[b + 2], a20); _mm512_store_ps(V[b + 2] + 16, a21); _mm512_store_ps(V[b + 3], a30); _mm512_store_ps(V[b + 3] + 16, a31); }
#pragma omp simd
        for (int t = 0; t < N; t++) { eu[t] = std::exp(-2 * h[t]); ed[t] = std::exp(2 * h[t]); }
        int last = -1; const __m512 one = _mm512_set1_ps(1);
        for (int z = 0; z < na; z++) {
          int t = ord[z]; int i = pm[ii[t]], j = pm[jj[t]], a = ru[i], b = rd[j]; __m512 q0 = _mm512_load_ps(Fuu[a]), q1 = _mm512_load_ps(Fuu[a] + 16);
          __m128 r = reduce2(_mm512_fmadd_ps(_mm512_load_ps(V[b]), q0, _mm512_mul_ps(_mm512_load_ps(V[b] + 16), q1)), _mm512_fmadd_ps(_mm512_load_ps(iv[b]), q0, _mm512_mul_ps(_mm512_load_ps(iv[b] + 16), q1)));
          float vq = _mm_cvtss_f32(r), cb = _mm_cvtss_f32(_mm_shuffle_ps(r, r, 1)); float det = V[b][a] * cb + iv[b][a] * (C.f[i][j] - vq);
          float fac = eu[i] * ed[j] * C.ev[i][j];
          if (H) {
            if (i != last) { last = i; const float *Ei = C.E + i * H, *Eii = C.Ei + i * H; for (int m = 0; m < H; m += 16) { __m512 p = _mm512_load_ps(P + m); _mm512_store_ps(PI + m, _mm512_mul_ps(p, _mm512_loadu_ps(Eii + m))); _mm512_store_ps(QI + m, _mm512_mul_ps(_mm512_sub_ps(one, p), _mm512_loadu_ps(Ei + m))); } }
            const float *Ej = C.E + j * H, *Eji = C.Ei + j * H; __m512 ac = one, ad = one; int m = 0;
            for (; m + 32 <= H; m += 32) { ac = _mm512_mul_ps(ac, _mm512_fmadd_ps(_mm512_load_ps(PI + m), _mm512_loadu_ps(Ej + m), _mm512_mul_ps(_mm512_load_ps(QI + m), _mm512_loadu_ps(Eji + m)))); ad = _mm512_mul_ps(ad, _mm512_fmadd_ps(_mm512_load_ps(PI + m + 16), _mm512_loadu_ps(Ej + m + 16), _mm512_mul_ps(_mm512_load_ps(QI + m + 16), _mm512_loadu_ps(Eji + m + 16)))); }
            for (; m < H; m += 16) ac = _mm512_mul_ps(ac, _mm512_fmadd_ps(_mm512_load_ps(PI + m), _mm512_loadu_ps(Ej + m), _mm512_mul_ps(_mm512_load_ps(QI + m), _mm512_loadu_ps(Eji + m))));
            fac *= _mm512_reduce_mul_ps(_mm512_mul_ps(ac, ad));
          }
          rb[bi[t]] -= A * double(det * fac);
        }
        if (O) {
          float wt = A; int n0 = __builtin_popcountll(mu & 0xffff), n1 = n0 + __builtin_popcountll(mu >> 16 & 0xffff), n2 = n1 + __builtin_popcountll(mu >> 32 & 0xffff); __m512 w = _mm512_set1_ps(wt); u64 m = md;
          alignas(64) float row[NH + 16];
          for (int t = 0; t < NH; t++) { int d = __builtin_ctzll(m); m &= m - 1; float *o = Gf + N * d; memcpy(row, iv[t], sizeof(float) * NH);
            _mm512_store_ps(o, _mm512_fmadd_ps(w, _mm512_maskz_expand_ps((__mmask16)mu, _mm512_loadu_ps(row)), _mm512_load_ps(o))); _mm512_store_ps(o + 16, _mm512_fmadd_ps(w, _mm512_maskz_expand_ps((__mmask16)(mu >> 16), _mm512_loadu_ps(row + n0)), _mm512_load_ps(o + 16)));
            _mm512_store_ps(o + 32, _mm512_fmadd_ps(w, _mm512_maskz_expand_ps((__mmask16)(mu >> 32), _mm512_loadu_ps(row + n1)), _mm512_load_ps(o + 32))); _mm512_store_ps(o + 48, _mm512_fmadd_ps(w, _mm512_maskz_expand_ps((__mmask16)(mu >> 48), _mm512_loadu_ps(row + n2)), _mm512_load_ps(o + 48))); }
          float *x = bx[nbuf], *t = bt[nbuf]; const __m512 mo = _mm512_set1_ps(-1); for (int z = 0; z < 4; z++) { __m512 y = _mm512_mask_mov_ps(mo, (__mmask16)(mu >> (16 * z)), one); _mm512_store_ps(x + 16 * z, y); _mm512_store_ps(t + H + 16 * z, _mm512_mul_ps(y, _mm512_set1_ps(0.5f * wt))); }
          for (int m = 0; m < H; m++) t[m] = wt * (2 * P[m] - 1);
          if (++nbuf == 8) flush();
        }
      }
      if (O) { flush(); const int *mf = C.mf.data(), *mv = C.mv.data(), *mw = C.mw.data(); int w = NC * 16;
        for (int z = 0; z < N * N; z++) if (mf[z] >= 0) O[mf[z]] += Gf[z];
        for (int i = 0; i < N; i++) { const float *r = Gw + size_t(i) * w; for (int m = 0; m < H; m++) if (mw[i * H + m] >= 0) O[mw[i * H + m]] += r[m]; for (int j = 0; j < N; j++) if (mv[i * N + j] >= 0) O[mv[i * N + j]] += r[H + j]; } }
    }
    double off = 0; for (int t = 0; t < na; t++) off += 2 * e->J[bi[t]] * rb[bi[t]]; if (part) { part[0] = off; part[1] = totk; part[2] = diag; return; } El = diag + off / totk; lp = ref + std::log(std::fabs(tot)); sgn = tot < 0 ? -1 : 1;
    if (O) { float s = 1 / totk; for (int p = 0; p < e->np; p++) O[p] *= s; }
  }
};
extern "C" {
// rows: nw * (nmeas + 1); wt: weight of each row (rejected proposals are used too)
void big_run(void *pb, void *ps, int nw, u64 *conf, u64 *seed, int nmeas, int nprop, double eps, double *El, double *lp, float *O, double *wt, u64 *xs, double *info) {
  Big B; B.e = (EF *)pb; B.prep(); EF *s = (EF *)ps; double na = 0, nk = 0, ts = 0, tb = 0; const int R_ = nmeas + 1;
#pragma omp parallel reduction(+ : na, nk, ts, tb)
  {
    auto w = s->make(); vector<double> rat(s->nimg); auto *vv = (DT(*)[NH])aligned_alloc(64, sizeof(DT) * NH * s->nimg); auto *qq = (DT(*)[NH])aligned_alloc(64, sizeof(DT) * NH * s->nimg); auto *cc = (double(*)[4])aligned_alloc(64, sizeof(double) * 4 * std::max(2, s->nimg));
#pragma omp for schedule(dynamic, 1)
    for (int iw = 0; iw < nw; iw++) {
      u64 x = conf[iw]; Rng rg{seed[iw]}; long q0 = long(iw) * R_; int kp; double sg; w.up = x; s->refresh(w); double cur_d = dens(w, s->nimg), ls = w.scale + 0.5 * std::log(cur_d), lb;
      double g0, dum; { // first guess of the scale: one pass with everything kept
        B.eval(x, ls, 0, g0, sg, dum, nullptr, kp); }
      B.eval(x, g0, eps, lb, sg, El[q0], O ? O + q0 * B.e->np : nullptr, kp); lp[q0] = lb; wt[q0] = 0; if (xs) xs[q0] = x; long cur = q0; int since = 0;
      for (int im = 1; im <= nmeas; im++) {
        double t0 = omp_get_wtime();
        for (int t = 0; t < nprop; t++) { u64 z = rg.next(); auto &b = s->bonds[z & 255]; int i = b.i, j = b.j; if (((w.up >> i) ^ (w.up >> j) ^ 1) & 1) continue; if (!(w.up >> i & 1)) std::swap(i, j);
          double ss = s->ratio(w, i, j, rat.data(), vv, qq, cc); double ab = 0; for (int q = 0; q < s->nimg; q++) ab += std::fabs(rat[q] * w.im[q].amp); double p1 = ss * ss + DS * ab * ab; if (p1 > cur_d * rg.uni()) { s->accept(w, i, j, rat.data(), ss, vv, qq, cc); cur_d = dens(w, s->nimg); if (++since == REFRESH) { s->refresh(w); since = 0; cur_d = dens(w, s->nimg); } } }
        double t1 = omp_get_wtime(); double ls1 = w.scale + 0.5 * std::log(cur_d), lb1; long q = q0 + im;
        B.eval(w.up, lb + ls1 - ls, eps, lb1, sg, El[q], O ? O + q * B.e->np : nullptr, kp); nk += kp; lp[q] = lb1; if (xs) xs[q] = w.up;
        double p = std::min(1.0, std::exp(2 * ((lb1 - lb) - (ls1 - ls)))); wt[q] = p; wt[cur] += 1 - p; na += p;
        if (rg.uni() < p) { cur = q; x = w.up; lb = lb1; ls = ls1; } else { w.up = x; s->refresh(w); since = 0; cur_d = dens(w, s->nimg); }
        double t2 = omp_get_wtime(); ts += t1 - t0; tb += t2 - t1;
      }
      conf[iw] = x; seed[iw] = rg.s;
    }
    s->drop(w); free(vv); free(qq); free(cc);
  }
  double n = double(nw) * nmeas; info[0] = na / n; info[1] = nk / n; info[2] = ts / n; info[3] = tb / n;
}
void big_eval(void *pb, int n, const u64 *conf, double ref, double eps, double *El, double *la, double *sg, float *O) {
  Big B; B.e = (EF *)pb; B.prep();
#pragma omp parallel for schedule(dynamic, 1)
  for (int q = 0; q < n; q++) { int kp; double g, d; B.eval(conf[q], ref, 0, g, sg[q], d, nullptr, kp); B.eval(conf[q], g, eps, la[q], sg[q], El[q], O ? O + size_t(q) * B.e->np : nullptr, kp); }
}
}

extern "C" void big_cut(void *pb, int n, const u64 *conf, double eps, double *El, double *la, double *sg) {
  Big B; B.e = (EF *)pb; B.prep();
#pragma omp parallel for schedule(dynamic, 1)
  for (int q = 0; q < n; q++) { int kp; double g, d; B.eval<true>(conf[q], 0.0, 1e300, g, sg[q], d, nullptr, kp); B.eval<true>(conf[q], g, eps, la[q], sg[q], El[q], nullptr, kp); }
}

extern "C" void dir_run(void *pb, int nw, u64 *conf, u64 *seed, int ntherm, int nmeas, int nprop, double eps, double *El, double *lp, float *O, u64 *xs, double *info) {
  Big B; B.e = (EF *)pb; B.prep(); EF *e = B.e; double na = 0, nt = 0, nk = 0, ts = 0, tb = 0;
#pragma omp parallel reduction(+ : na, nt, nk, ts, tb)
  {
    auto w = e->make(); vector<double> rat(e->nimg); auto *vv = (DT(*)[NH])aligned_alloc(64, sizeof(DT) * NH * e->nimg); auto *qq = (DT(*)[NH])aligned_alloc(64, sizeof(DT) * NH * e->nimg); auto *cc = (double(*)[4])aligned_alloc(64, sizeof(double) * 4 * std::max(2, e->nimg));
#pragma omp for schedule(dynamic, 1)
    for (int iw = 0; iw < nw; iw++) {
      w.up = conf[iw]; Rng rg{seed[iw]}; e->refresh(w); int since = 0;
      for (int im = 0; im < nmeas; im++) {
        double t0 = omp_get_wtime(); int todo = nprop + (im == 0 ? ntherm : 0);
        for (int t = 0; t < todo; t++) { u64 z = rg.next(); auto &b = e->bonds[z & 255]; int i = b.i, j = b.j; nt++; if (((w.up >> i) ^ (w.up >> j) ^ 1) & 1) continue; if (!(w.up >> i & 1)) std::swap(i, j);
          double s = e->ratio(w, i, j, rat.data(), vv, qq, cc); double r = s / w.tot; if (r * r > rg.uni()) { e->accept(w, i, j, rat.data(), s, vv, qq, cc); na++; if (++since == REFRESH) { e->refresh(w); since = 0; } } }
        double t1 = omp_get_wtime(); long q = long(iw) * nmeas + im; double a, sg; int kp; B.eval(w.up, 0, eps, a, sg, El[q], O ? O + q * e->np : nullptr, kp, &w); lp[q] = w.scale + std::log(std::fabs(w.tot)); if (xs) xs[q] = w.up; nk += kp;
        double t2 = omp_get_wtime(); ts += t1 - t0; tb += t2 - t1;
      }
      conf[iw] = w.up; seed[iw] = rg.s;
    }
    e->drop(w); free(vv); free(qq); free(cc);
  }
  double n = double(nw) * nmeas; info[0] = na / nt; info[1] = nk / n; info[2] = ts / n; info[3] = tb / n;
}

#include <atomic>
#include <sched.h>
struct SpinBar { alignas(64) std::atomic<int> n{0}; alignas(64) std::atomic<int> ph{0}; int T = 1;
  void wait() { int p = ph.load(std::memory_order_relaxed); if (n.fetch_add(1, std::memory_order_acq_rel) == T - 1) { n.store(0, std::memory_order_relaxed); ph.store(p + 1, std::memory_order_release); } else { int c = 0; while (ph.load(std::memory_order_acquire) == p) { _mm_pause(); if (++c > 20000) { sched_yield(); c = 0; } } } } };
// all threads work on one walker at a time, each on its own images; every thread keeps the same copy of the shared numbers
extern "C" void img_run(void *pb, int nw, u64 *conf, u64 *seed, int ntherm, int nmeas, int nprop, double eps, double *El, double *lp, float *O, u64 *xs, double *info) {
  Big B; B.e = (EF *)pb; B.prep(); EF *e = B.e; int T = omp_get_max_threads(); SpinBar bar; bar.T = T; const int NI = e->nimg, np = e->np;
  static EF::Walker W; static int have = 0; if (have != NI * 4096 + e->Hmax) { W = e->make(); have = NI * 4096 + e->Hmax; }
  static vector<double> rat, la, sg; rat.resize(NI); la.resize(NI); sg.resize(NI);
  auto *vv = (DT(*)[NH])aligned_alloc(64, sizeof(DT) * NH * NI); auto *qq = (DT(*)[NH])aligned_alloc(64, sizeof(DT) * NH * NI); auto *cc = (double(*)[4])aligned_alloc(64, sizeof(double) * 4 * std::max(2, NI));
  struct alignas(128) Slot { double a[8]; }; vector<Slot> sl(T); double na = 0, nt = 0, nk = 0, ts = 0, tb = 0;
#pragma omp parallel num_threads(T)
  {
    const int me = omp_get_thread_num(), q0 = long(NI) * me / T, q1 = long(NI) * (me + 1) / T, p0 = (long(np) * me / T) & ~15l, p1 = me == T - 1 ? np : (long(np) * (me + 1) / T) & ~15l;
    static thread_local vector<float> Ot; if (O) Ot.resize(np); static vector<float *> op(64); op[me] = Ot.data();
    auto sum = [&](double x) { sl[me].a[0] = x; bar.wait(); double s = 0; for (int t = 0; t < T; t++) s += sl[t].a[0]; bar.wait(); return s; };
    for (int iw = 0; iw < nw; iw++) {
      u64 up = conf[iw]; Rng rg{seed[iw]}; double scale = 0, tot = 0; int since = 0;
      auto refr = [&]() { double mx = -1e300; for (int k = 0; k < e->K; k++) for (int g = std::max(0, q0 - e->off[k]); g < std::min(e->c[k]->G, q1 - e->off[k]); g++) { int q = e->off[k] + g; e->image<true>(k, g, up, W.im[q], e->Pof(W, q), la[q], sg[q]); mx = std::max(mx, la[q]); }
        sl[me].a[0] = mx; bar.wait(); mx = -1e300; for (int t = 0; t < T; t++) mx = std::max(mx, sl[t].a[0]); bar.wait(); scale = mx; double s = 0; for (int q = q0; q < q1; q++) { W.im[q].amp = sg[q] * std::exp(la[q] - mx); s += W.im[q].amp; } tot = sum(s); since = 0; };
      refr();
      for (int im = 0; im < nmeas; im++) {
        double t0 = omp_get_wtime(); int todo = nprop + (im == 0 ? ntherm : 0);
        for (int t = 0; t < todo; t++) { u64 z = rg.next(); auto &b = e->bonds[z & 255]; int i = b.i, j = b.j; if (me == 0) nt++; if (((up >> i) ^ (up >> j) ^ 1) & 1) continue; if (!(up >> i & 1)) std::swap(i, j);
          double s = sum(e->ratio(W, i, j, rat.data(), vv, qq, cc, q0, q1)); double r = s / tot;
          if (r * r > rg.uni()) { up ^= (1ull << i) | (1ull << j); tot = sum(e->accept_part(W, i, j, up, scale, rat.data(), vv, qq, cc, q0, q1)); if (me == 0) na++; if (++since == REFRESH || std::fabs(tot) < 1e-20 || std::fabs(tot) > 1e20) refr(); } }
        double t1 = omp_get_wtime(); long q = long(iw) * nmeas + im; double a, sgn, dum, part[3]; int kp; 
        EF::Walker w2 = W; w2.tot = tot; w2.scale = scale; w2.up = up;
        B.eval(up, 0, eps, a, sgn, dum, O ? Ot.data() : nullptr, kp, &w2, q0, q1, part); double off = sum(part[0]), tk = sum(part[1]);
        if (me == 0) { El[q] = part[2] + off / tk; lp[q] = scale + std::log(std::fabs(tot)); if (xs) xs[q] = up; }
        if (O) { float *o = O + q * np; float f = 1 / tk; for (int p = p0; p < p1; p++) { float s = 0; for (int t = 0; t < T; t++) s += op[t][p]; o[p] = s * f * sl[0].a[0] * 0 + s * f; } bar.wait(); }
        double t2 = omp_get_wtime(); if (me == 0) { ts += t1 - t0; tb += t2 - t1; } double k_ = sum(kp); if (me == 0) nk += k_;
      }
      if (me == 0) { conf[iw] = up; seed[iw] = rg.s; } bar.wait();
    }
  }
  free(vv); free(qq); free(cc); double n = double(nw) * nmeas; info[0] = na / nt; info[1] = nk / n; info[2] = ts * T / n; info[3] = tb * T / n;
}
