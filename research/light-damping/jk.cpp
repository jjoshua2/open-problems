// Open L x L J1-J2 model: sampling (swaps of antiparallel neighbours), complex local energies and derivatives of
// log psi = 1/2 s.J.s + sum_R [ (a + i a2).u_R + (c + i c2).tanh(u_R B + b_R) ],  u_R = log cosh(t_R), t_R = K x K filters; the sign rule sits in the bond list.
// F = G = 16. g++ -O3 -march=native -ffast-math -fopenmp -shared -fPIC
#include <immintrin.h>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <vector>
#include <omp.h>
typedef __m512 V;
struct P { int N, K2; const float *J, *W, *B, *b, *a, *c, *a2, *c2; const int *nbr; };
static inline V em2(V q) { V x = _mm512_max_ps(_mm512_mul_ps(q, _mm512_set1_ps(-2.f * 1.44269504f)), _mm512_set1_ps(-126.f)); V n = _mm512_roundscale_ps(x, 0), r = _mm512_sub_ps(x, n), p = _mm512_set1_ps(1.5353362e-4f);
    const float k[6] = {1.3398874e-3f, 9.6184370e-3f, 5.5503324e-2f, 2.4022648e-1f, 6.9314718e-1f, 1.f}; for (int i = 0; i < 6; i++) p = _mm512_fmadd_ps(p, r, _mm512_set1_ps(k[i])); return _mm512_scalef_ps(p, n); }
static inline V sgn(V r, V y) { return _mm512_castsi512_ps(_mm512_or_si512(_mm512_castps_si512(r), _mm512_and_si512(_mm512_castps_si512(y), _mm512_set1_epi32(0x80000000)))); }
static inline V vtanh(V y) { V e = em2(_mm512_abs_ps(y)), o = _mm512_set1_ps(1.f); return sgn(_mm512_div_ps(_mm512_sub_ps(o, e), _mm512_add_ps(o, e)), y); }
static inline V vlc(V t) { V q = _mm512_abs_ps(t), e = em2(q), s = _mm512_div_ps(e, _mm512_add_ps(e, _mm512_set1_ps(2.f))), z = _mm512_mul_ps(s, s), p = _mm512_set1_ps(2.f / 13); for (int k = 11; k > 0; k -= 2) p = _mm512_fmadd_ps(p, z, _mm512_set1_ps(2.f / k)); return _mm512_sub_ps(_mm512_fmadd_ps(p, s, q), _mm512_set1_ps(0.69314718f)); }
static inline void act(const P &p, V t, const float *b, V &u, V &v) { alignas(64) float w[16]; u = vlc(t); _mm512_store_ps(w, u); V s[4] = {_mm512_loadu_ps(b), _mm512_setzero_ps(), _mm512_setzero_ps(), _mm512_setzero_ps()};
    for (int f = 0; f < 16; f += 4) for (int g = 0; g < 4; g++) s[g] = _mm512_fmadd_ps(_mm512_set1_ps(w[f + g]), _mm512_loadu_ps(p.B + 16 * (f + g)), s[g]); v = vtanh(_mm512_add_ps(_mm512_add_ps(s[0], s[1]), _mm512_add_ps(s[2], s[3]))); }
static inline void val(const P &p, V t, const float *b, float &re, float &im) { V u, v; act(p, t, b, u, v);
    re = _mm512_reduce_add_ps(_mm512_fmadd_ps(u, _mm512_loadu_ps(p.a), _mm512_mul_ps(v, _mm512_loadu_ps(p.c)))); im = _mm512_reduce_add_ps(_mm512_fmadd_ps(u, _mm512_loadu_ps(p.a2), _mm512_mul_ps(v, _mm512_loadu_ps(p.c2)))); }
struct C { std::vector<float> t, g, h, jx, tn, gn, hn; C(int N) : t(16 * N + 16), g(N), h(N), jx(N), tn(16 * N + 16), gn(N), hn(N) {} };
static void cache(const P &p, const int8_t *x, C &q) { memset(q.t.data(), 0, 64 * p.N); memset(q.jx.data(), 0, 4 * p.N);
    for (int R = 0; R < p.N; R++) { V t = _mm512_setzero_ps(); for (int k = 0; k < p.K2; k++) { int i = p.nbr[R * p.K2 + k]; if (i < p.N) t = _mm512_fmadd_ps(_mm512_set1_ps(x[i]), _mm512_loadu_ps(p.W + 16 * k), t); } _mm512_storeu_ps(&q.t[16 * R], t); val(p, t, p.b + 16 * R, q.g[R], q.h[R]); }
    for (int j = 0; j < p.N; j++) for (int i = 0; i < p.N; i++) q.jx[i] += x[j] * p.J[j * p.N + i]; }
static inline void dswap(const P &p, const int8_t *x, C &q, int i, int j, double &dr, double &di, uint64_t *mk) {      // swap antiparallel i, j
    const float mi = -2.f * x[i], mj = -2.f * x[j]; mk[0] = mk[1] = mk[2] = mk[3] = 0; int L[128], n = 0;
    for (int s : {i, j}) for (int k = 0; k < p.K2; k++) { int R = p.nbr[s * p.K2 + k]; if (R >= p.N) continue; V d = _mm512_mul_ps(_mm512_set1_ps(s == i ? mi : mj), _mm512_loadu_ps(p.W + 16 * (p.K2 - 1 - k)));
        if (mk[R >> 6] >> (R & 63) & 1) _mm512_storeu_ps(&q.tn[16 * R], _mm512_add_ps(_mm512_loadu_ps(&q.tn[16 * R]), d)); else { mk[R >> 6] |= 1ull << (R & 63); L[n++] = R; _mm512_storeu_ps(&q.tn[16 * R], _mm512_add_ps(_mm512_loadu_ps(&q.t[16 * R]), d)); } }
    double r = 0, m = 0; for (int z = 0; z < n; z++) { int R = L[z]; val(p, _mm512_loadu_ps(&q.tn[16 * R]), p.b + 16 * R, q.gn[R], q.hn[R]); r += q.gn[R] - q.g[R]; m += q.hn[R] - q.h[R]; }
    dr = r + mi * q.jx[i] + mj * q.jx[j] + mi * mj * p.J[i * p.N + j]; di = m; }
static inline uint64_t rn(uint64_t &s) { s ^= s << 13; s ^= s >> 7; s ^= s << 17; return s * 2685821657736338717ULL; }
#define ARGS int N, int K2, const float *J, const float *W, const float *B, const float *b, const float *a, const float *c, const float *a2, const float *c2, const int *nbr
#define PP P p{N, K2, J, W, B, b, a, c, a2, c2, nbr}
extern "C" {
void sweep(ARGS, int n, int8_t *X, uint64_t *S, int ns, int nb, const int *bd, double *acc) { PP; double A = 0;
#pragma omp parallel for schedule(dynamic, 4) reduction(+ : A)
    for (int z = 0; z < n; z++) { int8_t *x = X + (size_t)z * N; C q(N); cache(p, x, q); uint64_t s = S[z], mk[4];
        for (int k = 0; k < ns * N; k++) { int e = (rn(s) >> 32) % nb, i = bd[2 * e], j = bd[2 * e + 1]; if (x[i] == x[j]) continue; double dr, di; dswap(p, x, q, i, j, dr, di, mk); double r = (rn(s) >> 11) * 0x1.0p-53;
            if (r < exp(2 * dr)) { A++; const float mi = -2.f * x[i], mj = -2.f * x[j]; for (int l = 0; l < N; l++) q.jx[l] += mi * J[i * N + l] + mj * J[j * N + l]; x[i] = -x[i]; x[j] = -x[j];
                for (int R = 0; R < N; R++) if (mk[R >> 6] >> (R & 63) & 1) { memcpy(&q.t[16 * R], &q.tn[16 * R], 64); q.g[R] = q.gn[R]; q.h[R] = q.hn[R]; } } }
        S[z] = s; }
    *acc = A / ((double)n * ns * N); }
void eloc(ARGS, int n, const int8_t *X, int nb, const int *bd, const double *dg, const double *od, double *E) { PP;      // dg s_i s_j on the diagonal, od for a swap (sign rule included)
#pragma omp parallel for schedule(dynamic, 4)
    for (int z = 0; z < n; z++) { const int8_t *x = X + (size_t)z * N; C q(N); cache(p, x, q); double er = 0, ei = 0, dr, di; uint64_t mk[4];
        for (int e = 0; e < nb; e++) { int i = bd[2 * e], j = bd[2 * e + 1]; er += dg[e] * x[i] * x[j]; if (x[i] != x[j]) { dswap(p, x, q, i, j, dr, di, mk); double w = od[e] * exp(dr); er += w * cos(di); ei += w * sin(di); } }
        E[2 * z] = er; E[2 * z + 1] = ei; } }
void grads(ARGS, const int *pair, int npair, const int *site, int nsite, int n, const int8_t *X, float *O, int np) { PP;      // two rows a sample (real, imaginary part); J, W, B, b, c, a, c2, a2
#pragma omp parallel for schedule(dynamic, 4)
    for (int z = 0; z < n; z++) { const int8_t *x = X + (size_t)z * N; C q(N); cache(p, x, q); memset(O + (size_t)2 * z * np, 0, 8 * (size_t)np); { float *oJ = O + (size_t)2 * z * np; for (int i = 0; i < N; i++) for (int j = i + 1; j < N; j++) oJ[pair[i * N + j]] += x[i] * x[j]; }
        for (int R = 0; R < N; R++) { alignas(64) float u[16], v[16], th[16]; V uu, vv; V t = _mm512_loadu_ps(&q.t[16 * R]); act(p, t, b + 16 * R, uu, vv); _mm512_store_ps(u, uu); _mm512_store_ps(v, vv); _mm512_store_ps(th, vtanh(t));
            for (int im = 0; im < 2; im++) { float *o = O + (size_t)(2 * z + im) * np + npair, *oB = o + K2 * 16, *ob = oB + 256, *oc = ob + nsite * 16, *oa = oc + 16; if (im) { oc += 32; oa += 32; } const float *cc = im ? c2 : c, *aa = im ? a2 : a; float s[16], w[16];
                for (int g = 0; g < 16; g++) { s[g] = cc[g] * (1 - v[g] * v[g]); oc[g] += v[g]; oa[g] += u[g]; ob[site[R] * 16 + g] += s[g]; }
                for (int f = 0; f < 16; f++) { float y = aa[f]; for (int g = 0; g < 16; g++) { y += B[16 * f + g] * s[g]; oB[16 * f + g] += u[f] * s[g]; } w[f] = y * th[f]; }
                for (int k = 0; k < K2; k++) { int i = nbr[R * K2 + k]; if (i < N) for (int f = 0; f < 16; f++) o[16 * k + f] += x[i] * w[f]; } } } } }
}
