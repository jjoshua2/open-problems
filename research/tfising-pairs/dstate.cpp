// The state of state.py as a compiled library for the QMBL verifier (adapters/qmbl_state.h): --state c:dstate.so --params X.dst. Double precision version of fstate.cpp.
// Every call computes log psi of each configuration from scratch; nothing is kept between calls. X.dst comes from todst.py.
// Filter outputs are sums of 7 table lookups, one per row of the window (all 2^7 sign patterns of that row are tabulated).
// exp, log cosh and tanh are series cut at an error of about 1e-11.   g++ -O3 -march=native -ffast-math -fopenmp -shared -fPIC dstate.cpp -o dstate.so
#include <immintrin.h>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <omp.h>
typedef __m512d V;
#define S1 _mm512_set1_pd
#define FMA _mm512_fmadd_pd
#define LD _mm512_load_pd
static int L, K, N, NP, per; static double *T, *C, *J, *B, *b, *a, *c, *m, *d;      // T[K][2^K][16], C[N][16], J upper triangle N x NP
static double *al(size_t n) { size_t z = (n * 8 + 191) / 64 * 64; double *p = (double *)aligned_alloc(64, z); memset(p, 0, z); return p; }
static inline V em2(V q) { V x = _mm512_max_pd(_mm512_mul_pd(q, S1(-2.8853900817779268)), S1(-1000.)); V n = _mm512_roundscale_pd(x, 0), r = _mm512_mul_pd(_mm512_sub_pd(x, n), S1(0.693147180559945309)), p = S1(1. / 362880);
    const double k[9] = {1. / 40320, 1. / 5040, 1. / 720, 1. / 120, 1. / 24, 1. / 6, .5, 1., 1.}; for (int i = 0; i < 9; i++) p = FMA(p, r, S1(k[i])); return _mm512_scalef_pd(p, n); }
static inline V rc(V y) { V r = _mm512_rcp14_pd(y); r = _mm512_mul_pd(r, _mm512_fnmadd_pd(r, y, S1(2.))); return _mm512_mul_pd(r, _mm512_fnmadd_pd(r, y, S1(2.))); }
static inline V sgn(V r, V y) { return _mm512_castsi512_pd(_mm512_or_si512(_mm512_castpd_si512(r), _mm512_and_si512(_mm512_castpd_si512(y), _mm512_set1_epi64(0x8000000000000000ull)))); }
static inline V lcth(V t, V &th) { V q = _mm512_abs_pd(t), e = em2(q), o = S1(1.); th = sgn(_mm512_mul_pd(_mm512_sub_pd(o, e), rc(_mm512_add_pd(o, e))), t);      // log cosh and tanh share exp
    V s = _mm512_mul_pd(e, rc(_mm512_add_pd(e, S1(2.)))), z = _mm512_mul_pd(s, s), p = S1(2. / 21); for (int k = 19; k > 0; k -= 2) p = FMA(p, z, S1(2. / k)); return _mm512_sub_pd(FMA(p, s, q), S1(0.693147180559945309)); }
static inline V vtanh(V y) { V e = em2(_mm512_abs_pd(y)), o = S1(1.); return sgn(_mm512_mul_pd(_mm512_sub_pd(o, e), rc(_mm512_add_pd(o, e))), y); }
static double one(const int8_t *x) {
    alignas(64) double xf[2048], u[16]; const int r = K / 2, M = (1 << K) - 1; uint64_t row[64] = {0};
    for (int i = 0; i < N; i++) { xf[i] = x[i]; if (x[i] > 0) row[i / L + r] |= 1ull << (i % L + r); }
    for (int i = N; i < NP; i++) xf[i] = 0;
    if (per) { for (int i = r; i < L + r; i++) { uint64_t w = row[i]; row[i] = w | (w >> L & ((1ull << r) - 1)) | (w << L & (((1ull << r) - 1) << (L + r))); }
        for (int k = 0; k < r; k++) { row[k] = row[k + L]; row[L + r + k] = row[r + k]; } }
    double o = 0; V E = _mm512_setzero_pd(), O = E; const V a0 = LD(a), a1 = LD(a + 8), c0 = LD(c), c1 = LD(c + 8), d0 = LD(d), d1 = LD(d + 8);
    for (int X = 0, i = 0; X < L; X++) for (int Y = 0; Y < L; Y++, i++) {
        V t0 = LD(C + 16 * i), t1 = LD(C + 16 * i + 8); for (int k = 0; k < K; k++) { const double *q = T + 16 * (((size_t)k << K) + (row[X + k] >> Y & M)); t0 = _mm512_add_pd(t0, LD(q)); t1 = _mm512_add_pd(t1, LD(q + 8)); }
        V h0, h1, q0 = lcth(t0, h0), q1 = lcth(t1, h1); _mm512_store_pd(u, q0); _mm512_store_pd(u + 8, q1); V v0[2] = {LD(b + 16 * i), _mm512_setzero_pd()}, v1[2] = {LD(b + 16 * i + 8), _mm512_setzero_pd()};
        for (int f = 0; f < 16; f++) { V w = S1(u[f]); v0[f & 1] = FMA(w, LD(B + 16 * f), v0[f & 1]); v1[f & 1] = FMA(w, LD(B + 16 * f + 8), v1[f & 1]); }
        E = FMA(vtanh(_mm512_add_pd(v0[0], v0[1])), c0, E); E = FMA(vtanh(_mm512_add_pd(v1[0], v1[1])), c1, E); E = FMA(q0, a0, FMA(q1, a1, E)); O = FMA(h0, d0, FMA(h1, d1, O)); o += m[i] * xf[i];
        V s[4] = {_mm512_setzero_pd(), _mm512_setzero_pd(), _mm512_setzero_pd(), _mm512_setzero_pd()}; const double *Ji = J + (size_t)i * NP; for (int j = (i + 1) & ~31; j < NP; j += 32) for (int k = 0; k < 4; k++) s[k] = FMA(LD(Ji + j + 8 * k), LD(xf + j + 8 * k), s[k]);
        E = FMA(S1(xf[i]), _mm512_add_pd(_mm512_add_pd(s[0], s[1]), _mm512_add_pd(s[2], s[3])), E); }
    double e = _mm512_reduce_add_pd(E); o = fabs(o + _mm512_reduce_add_pd(O)); return e + o + log1p(exp(-2 * o)); }
extern "C" {
int qmbl_init(const char *f) {
    FILE *h = fopen(f, "rb"); int q[4]; if (!h || fread(q, 4, 4, h) != 4) return 1; L = q[0]; K = q[1]; N = L * L; NP = (N + 31) / 32 * 32; per = q[2]; if (q[3] != 16 || N > 2016 || L + K > 62) return 2;
    auto rd = [&](size_t n) { double *p = al(n); if (fread(p, 8, n, h) != n) exit(3); return p; };
    T = rd((size_t)K * 16 << K); C = rd(N * 16); J = rd((size_t)N * NP); B = rd(256); b = rd(N * 16); a = rd(16); c = rd(16); m = rd(N); d = rd(16); fclose(h); return 0; }
void logpsi(const int8_t *x, int n, int ns, double *re, double *im) {
    if (ns != N) abort();
#pragma omp parallel for schedule(static)
    for (int z = 0; z < n; z++) { re[z] = one(x + (size_t)z * N); im[z] = 0; } }
}
