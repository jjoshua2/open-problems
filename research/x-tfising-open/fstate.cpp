// The state of state.py / state_p.py as a compiled library for the QMBL verifier (adapters/qmbl_state.h): --state c:fstate.so --params X.fst
// Every call computes log psi of each configuration from scratch; nothing is kept between calls. X.fst comes from tofst.py.
// Filter outputs are sums of 7 table lookups, one per row of the window (all 2^7 sign patterns of that row are tabulated).
// g++ -O3 -march=native -ffast-math -fopenmp -shared -fPIC fstate.cpp -o fstate.so
#include <immintrin.h>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <omp.h>
typedef __m512 V;
static int L, K, N, per, NP; static float *T, *C, *J, *B, *b, *a, *c, *m, *d;      // T[K][2^K][16], C[N][16], J upper triangle N x NP
static float *al(size_t n) { float *p = (float *)aligned_alloc(64, (n * 4 + 127) / 64 * 64); memset(p, 0, (n * 4 + 127) / 64 * 64); return p; }
static inline V em2(V q) { V x = _mm512_max_ps(_mm512_mul_ps(q, _mm512_set1_ps(-2.f * 1.44269504f)), _mm512_set1_ps(-126.f)); V n = _mm512_roundscale_ps(x, 0), r = _mm512_sub_ps(x, n), p = _mm512_set1_ps(1.5353362e-4f);
    const float k[6] = {1.3398874e-3f, 9.6184370e-3f, 5.5503324e-2f, 2.4022648e-1f, 6.9314718e-1f, 1.f}; for (int i = 0; i < 6; i++) p = _mm512_fmadd_ps(p, r, _mm512_set1_ps(k[i])); return _mm512_scalef_ps(p, n); }
static inline V sgn(V r, V y) { return _mm512_castsi512_ps(_mm512_or_si512(_mm512_castps_si512(r), _mm512_and_si512(_mm512_castps_si512(y), _mm512_set1_epi32(0x80000000)))); }
static inline V lcth(V t, V &th) { V q = _mm512_abs_ps(t), e = em2(q), o = _mm512_set1_ps(1.f), h = _mm512_div_ps(o, _mm512_add_ps(o, e)); th = sgn(_mm512_mul_ps(_mm512_sub_ps(o, e), h), t);      // log cosh and tanh share exp
    V s = _mm512_div_ps(e, _mm512_add_ps(e, _mm512_set1_ps(2.f))), z = _mm512_mul_ps(s, s), p = _mm512_set1_ps(2.f / 13); for (int k = 11; k > 0; k -= 2) p = _mm512_fmadd_ps(p, z, _mm512_set1_ps(2.f / k)); return _mm512_sub_ps(_mm512_fmadd_ps(p, s, q), _mm512_set1_ps(0.69314718f)); }
static inline V vtanh(V y) { V e = em2(_mm512_abs_ps(y)), o = _mm512_set1_ps(1.f); return sgn(_mm512_div_ps(_mm512_sub_ps(o, e), _mm512_add_ps(o, e)), y); }
static double one(const int8_t *x) {
    alignas(64) float xf[2048], u[16]; const int r = K / 2, M = (1 << K) - 1; uint64_t row[64] = {0};
    for (int i = 0; i < N; i++) { xf[i] = x[i]; if (x[i] > 0) row[i / L + r] |= 1ull << (i % L + r); }
    for (int i = N; i < NP; i++) xf[i] = 0;
    if (per) { for (int i = r; i < L + r; i++) { uint64_t w = row[i]; row[i] = w | (w >> L & ((1ull << r) - 1)) | (w << L & (((1ull << r) - 1) << (L + r))); }
        for (int k = 0; k < r; k++) { row[k] = row[k + L]; row[L + r + k] = row[r + k]; } }
    double e = 0, o = 0; const V va = _mm512_load_ps(a), vc = _mm512_load_ps(c), vd = _mm512_load_ps(d);
    for (int X = 0, i = 0; X < L; X++) for (int Y = 0; Y < L; Y++, i++) {
        V t = _mm512_load_ps(C + 16 * i); for (int k = 0; k < K; k++) t = _mm512_add_ps(t, _mm512_load_ps(T + 16 * (((size_t)k << K) + (row[X + k] >> Y & M))));
        V th, q = lcth(t, th); _mm512_store_ps(u, q); V v = _mm512_load_ps(b + 16 * i); for (int f = 0; f < 16; f++) v = _mm512_fmadd_ps(_mm512_set1_ps(u[f]), _mm512_load_ps(B + 16 * f), v);
        e += _mm512_reduce_add_ps(_mm512_fmadd_ps(vtanh(v), vc, _mm512_mul_ps(q, va))); o += _mm512_reduce_add_ps(_mm512_mul_ps(th, vd)) + m[i] * xf[i];
        V s = _mm512_setzero_ps(); const float *Ji = J + (size_t)i * NP; for (int j = (i + 1) & ~15; j < NP; j += 16) s = _mm512_fmadd_ps(_mm512_load_ps(Ji + j), _mm512_load_ps(xf + j), s);
        e += xf[i] * _mm512_reduce_add_ps(s); }
    o = fabs(o); return e + o + log1p(exp(-2 * o)); }
extern "C" {
int qmbl_init(const char *f) {
    FILE *h = fopen(f, "rb"); int q[4]; if (!h || fread(q, 4, 4, h) != 4) return 1; L = q[0]; K = q[1]; per = q[2]; N = L * L; NP = (N + 15) / 16 * 16; if (q[3] != 16 || N > 2048 || L + K > 62) return 2;
    auto rd = [&](size_t n) { float *p = al(n); if (fread(p, 4, n, h) != n) exit(3); return p; };
    T = rd((size_t)K * 16 << K); C = rd(N * 16); J = rd((size_t)N * NP); B = rd(256); b = rd(N * 16); a = rd(16); c = rd(16); m = rd(N); d = rd(16); fclose(h); return 0; }
void logpsi(const int8_t *x, int n, int ns, double *re, double *im) {
    if (ns != N) abort();
#pragma omp parallel for schedule(static)
    for (int z = 0; z < n; z++) { re[z] = one(x + (size_t)z * N); im[z] = 0; } }
}
