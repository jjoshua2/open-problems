// Sampling, local energies and derivatives for vmc.py's state. g++ -O3 -march=native -ffast-math -fopenmp -shared -fPIC
#include <cmath>
#include <cstdint>
#include <cstring>
#include <vector>
#include <omp.h>
struct P { int N, K2, F, G; const float *J, *W, *B, *b, *a, *c, *m, *d; const int *nbr; };   // J N*N (no diagonal), W K2*F, B F*G, b N*G, nbr N*K2 (N = outside)
#define VEC _Pragma("omp simd")
#include <immintrin.h>
typedef __m512 V;
static inline V vexp_m2abs(V q) {        // exp(-2q) for q >= 0
    V x = _mm512_mul_ps(q, _mm512_set1_ps(-2.f * 1.44269504f)); x = _mm512_max_ps(x, _mm512_set1_ps(-126.f)); V n = _mm512_roundscale_ps(x, 0), r = _mm512_sub_ps(x, n);
    V p = _mm512_set1_ps(1.5353362e-4f); const float c[6] = {1.3398874e-3f, 9.6184370e-3f, 5.5503324e-2f, 2.4022648e-1f, 6.9314718e-1f, 1.f};
    for (int k = 0; k < 6; k++) p = _mm512_fmadd_ps(p, r, _mm512_set1_ps(c[k])); return _mm512_scalef_ps(p, n); }
static inline V vlogcosh(V t) { V q = _mm512_abs_ps(t), e = vexp_m2abs(q), s = _mm512_div_ps(e, _mm512_add_ps(e, _mm512_set1_ps(2.f))), z = _mm512_mul_ps(s, s);
    V p = _mm512_set1_ps(2.f / 13); for (int k = 11; k > 0; k -= 2) p = _mm512_fmadd_ps(p, z, _mm512_set1_ps(2.f / k)); return _mm512_sub_ps(_mm512_fmadd_ps(p, s, q), _mm512_set1_ps(0.69314718f)); }
static inline V vtanh(V y) { V e = vexp_m2abs(_mm512_abs_ps(y)), o = _mm512_set1_ps(1.f), r = _mm512_div_ps(_mm512_sub_ps(o, e), _mm512_add_ps(o, e)); return _mm512_castsi512_ps(_mm512_or_si512(_mm512_castps_si512(r), _mm512_and_si512(_mm512_castps_si512(y), _mm512_set1_epi32(0x80000000)))); }
template <int f16, int g16> static inline float gvalT(const P &p, const float *t, const float *b, float &od) {   // F = 16 f16, G = 16 g16
    alignas(64) float u[16 * f16]; V s = _mm512_setzero_ps(), v[g16], w = s;
    for (int q = 0; q < f16; q++) { V y = _mm512_loadu_ps(t + 16 * q), x = vlogcosh(y); w = _mm512_fmadd_ps(vtanh(y), _mm512_loadu_ps(p.d + 16 * q), w); _mm512_store_ps(u + 16 * q, x); s = _mm512_fmadd_ps(x, _mm512_loadu_ps(p.a + 16 * q), s); }
    for (int g = 0; g < g16; g++) v[g] = _mm512_loadu_ps(b + 16 * g);
    for (int f = 0; f < 16 * f16; f++) { V uf = _mm512_set1_ps(u[f]); for (int g = 0; g < g16; g++) v[g] = _mm512_fmadd_ps(uf, _mm512_loadu_ps(p.B + f * 16 * g16 + 16 * g), v[g]); }
    for (int g = 0; g < g16; g++) s = _mm512_fmadd_ps(vtanh(v[g]), _mm512_loadu_ps(p.c + 16 * g), s);
    od = _mm512_reduce_add_ps(w); return _mm512_reduce_add_ps(s); }
static inline float gval(const P &p, const float *t, const float *b, float &od) {
    if (p.F == 16) return p.G == 16 ? gvalT<1, 1>(p, t, b, od) : gvalT<1, 2>(p, t, b, od);
    return p.G == 16 ? gvalT<2, 1>(p, t, b, od) : gvalT<2, 2>(p, t, b, od); }      // F and G are 16 or 32
static inline double lc(double x) { x = fabs(x); return x + log1p(exp(-2 * x)); }
static void cache(const P &p, const int8_t *x, float *t, float *g0, float *jx, float *o0, double &Od) {
    Od = 0; memset(t, 0, sizeof(float) * p.N * p.F);
    for (int R = 0; R < p.N; R++) { for (int k = 0; k < p.K2; k++) { int i = p.nbr[R * p.K2 + k]; if (i < p.N) { const float xi = x[i], *w = p.W + k * p.F; VEC for (int f = 0; f < p.F; f++) t[R * p.F + f] += xi * w[f]; } } g0[R] = gval(p, t + R * p.F, p.b + R * p.G, o0[R]); Od += o0[R] + p.m[R] * x[R]; }
    memset(jx, 0, sizeof(float) * p.N); for (int j = 0; j < p.N; j++) { const float xj = x[j], *Jj = p.J + j * p.N; VEC for (int i = 0; i < p.N; i++) jx[i] += xj * Jj[i]; }
}
static inline float dflip(const P &p, const int8_t *x, const float *t, const float *g0, const float *jx, const float *o0, double Od, int i, float *tn, float *gn, float *on, double &On) {
    float d = 0, D = 0; const float m = -2.f * x[i];
    for (int k = 0; k < p.K2; k++) { int R = p.nbr[i * p.K2 + k]; if (R >= p.N) continue; const float *w = p.W + (p.K2 - 1 - k) * p.F, *tr = t + R * p.F; float *q = tn + k * p.F;
        VEC for (int f = 0; f < p.F; f++) q[f] = tr[f] + m * w[f]; gn[k] = gval(p, q, p.b + R * p.G, on[k]); d += gn[k] - g0[R]; D += on[k] - o0[R]; }
    On = Od + D + m * p.m[i]; return d + m * jx[i] + (float)(lc(On) - lc(Od));
}
static inline uint64_t rn(uint64_t &s) { s ^= s << 13; s ^= s >> 7; s ^= s << 17; return s * 2685821657736338717ULL; }
extern "C" {
void sweep(int N, int K2, int F, int G, const float *J, const float *W, const float *B, const float *b, const float *a, const float *c, const float *m, const float *d, const int *nbr, int n, int8_t *X, uint64_t *S, int ns, double *acc) {
    P p{N, K2, F, G, J, W, B, b, a, c, m, d, nbr}; double A = 0;
#pragma omp parallel for schedule(dynamic, 4) reduction(+ : A)
    for (int z = 0; z < n; z++) { int8_t *x = X + (size_t)z * N; std::vector<float> t(N * F), g0(N), jx(N), tn(K2 * F), gn(K2), o0(N), on(K2); double Od, On; cache(p, x, t.data(), g0.data(), jx.data(), o0.data(), Od); uint64_t s = S[z];
        for (int q = 0; q < ns * N; q++) { int i = (rn(s) >> 32) % N; float d = dflip(p, x, t.data(), g0.data(), jx.data(), o0.data(), Od, i, tn.data(), gn.data(), on.data(), On); double r = (rn(s) >> 11) * 0x1.0p-53;
            if (r < exp(2. * d)) { A++; Od = On; const float m = -2.f * x[i]; const float *Ji = J + (size_t)i * N; VEC for (int j = 0; j < N; j++) jx[j] += m * Ji[j]; x[i] = -x[i];
                for (int k = 0; k < K2; k++) { int R = nbr[i * K2 + k]; if (R < N) { memcpy(&t[R * F], &tn[k * F], 4 * F); g0[R] = gn[k]; o0[R] = on[k]; } } } }
        S[z] = s; }
    *acc = A / ((double)n * ns * N); }
void eloc(int N, int K2, int F, int G, const float *J, const float *W, const float *B, const float *b, const float *a, const float *c, const float *m, const float *d, const int *nbr, int n, const int8_t *X, float h, int ne, const int *ed, double *E) {
    P p{N, K2, F, G, J, W, B, b, a, c, m, d, nbr};
#pragma omp parallel for schedule(dynamic, 4)
    for (int z = 0; z < n; z++) { const int8_t *x = X + (size_t)z * N; std::vector<float> t(N * F), g0(N), jx(N), tn(K2 * F), gn(K2), o0(N), on(K2); double Od, On; cache(p, x, t.data(), g0.data(), jx.data(), o0.data(), Od);
        double e = 0; for (int q = 0; q < ne; q++) e -= x[ed[2 * q]] * x[ed[2 * q + 1]]; for (int i = 0; i < N; i++) e -= h * exp((double)dflip(p, x, t.data(), g0.data(), jx.data(), o0.data(), Od, i, tn.data(), gn.data(), on.data(), On)); E[z] = e; } }
void grads(int N, int K2, int F, int G, const float *W, const float *B, const float *b, const float *a, const float *c, const float *m, const float *d, const int *nbr, const int *pair, int npair, const int *site, int nsite, int n, const int8_t *X, float *O, int np) {
    // columns: J (npair), W (K2 F), B (F G), b (nsite G), c (G), a (F), m (nsite), d (F)
#pragma omp parallel for schedule(dynamic, 4)
    for (int z = 0; z < n; z++) { const int8_t *x = X + (size_t)z * N; float *o = O + (size_t)z * np; memset(o, 0, 4 * (size_t)np); float *oJ = o, *oW = oJ + npair, *oB = oW + K2 * F, *ob = oB + F * G, *oc = ob + nsite * G, *oa = oc + G, *om = oa + F, *od = om + nsite;
        double Od = 0; for (int R = 0; R < N; R++) { Od += m[R] * x[R]; om[site[R]] += x[R]; float t[64] = {0}; for (int k = 0; k < K2; k++) { int i = nbr[R * K2 + k]; if (i < N) { const float xi = x[i]; VEC for (int f = 0; f < F; f++) t[f] += xi * W[k * F + f]; } } VEC for (int f = 0; f < F; f++) t[f] = tanhf(t[f]); for (int f = 0; f < F; f++) { Od += d[f] * t[f]; od[f] += t[f]; } }
        const float TO = (float)tanh(Od); for (int q = 0; q < nsite; q++) om[q] *= TO; for (int f = 0; f < F; f++) od[f] *= TO;
        for (int i = 0; i < N; i++) for (int j = i + 1; j < N; j++) oJ[pair[i * N + j]] += x[i] * x[j];
        for (int R = 0; R < N; R++) { float t[64] = {0}, u[64], v[64], s[64], w[64], dt[64];
            for (int k = 0; k < K2; k++) { int i = nbr[R * K2 + k]; if (i < N) { const float xi = x[i]; VEC for (int f = 0; f < F; f++) t[f] += xi * W[k * F + f]; } }
            VEC for (int f = 0; f < F; f++) { float q = fabsf(t[f]); u[f] = q + log1pf(expf(-2 * q)) - 0.69314718f; dt[f] = tanhf(t[f]); }
            for (int g = 0; g < G; g++) v[g] = b[R * G + g];
            for (int f = 0; f < F; f++) VEC for (int g = 0; g < G; g++) v[g] += u[f] * B[f * G + g];
            VEC for (int g = 0; g < G; g++) { v[g] = tanhf(v[g]); s[g] = c[g] * (1 - v[g] * v[g]); }
            for (int f = 0; f < F; f++) { float q = a[f]; VEC for (int g = 0; g < G; g++) { q += B[f * G + g] * s[g]; } w[f] = q * dt[f] + TO * d[f] * (1 - dt[f] * dt[f]); oa[f] += u[f]; VEC for (int g = 0; g < G; g++) oB[f * G + g] += u[f] * s[g]; }
            for (int g = 0; g < G; g++) { oc[g] += v[g]; ob[site[R] * G + g] += s[g]; }
            for (int k = 0; k < K2; k++) { int i = nbr[R * K2 + k]; if (i < N) { const float xi = x[i]; VEC for (int f = 0; f < F; f++) oW[k * F + f] += xi * w[f]; } } } } }
}
