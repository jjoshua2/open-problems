// Open L x L Heisenberg model, positive state after the sublattice sign: sampling with swaps of antiparallel neighbours, local energies, derivatives.
// log psi = 1/2 s.J.s + sum_R [ a(w).u1 + c2(w).h2 + c3(w).h3 ] + sum_k gl_k w^(k+1),  w = (staggered moment per site)^2 / 0.12, a(w) = sum_p a_p w^p (p < 4),  u1 = log cosh(7x7 filters of s),  h2 = tanh(b2 + B2.D2*u1),  h3 = tanh(b3 + B3.D3*h2);  D = 5x5 per channel, B mixes 16 channels.
// Parameter order: J, W, D2, B2, D3, B3, a, c2, c3, b2, b3, gl.   g++ -O3 -march=native -ffast-math -fopenmp -shared -fPIC
#include <immintrin.h>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <vector>
#include <omp.h>
typedef __m512 V;
#define LD _mm512_loadu_ps
#define ST _mm512_storeu_ps
#define FMA _mm512_fmadd_ps
#define S1 _mm512_set1_ps
static inline V em2(V q) { V x = _mm512_max_ps(_mm512_mul_ps(q, S1(-2.f * 1.44269504f)), S1(-126.f)); V n = _mm512_roundscale_ps(x, 0), r = _mm512_sub_ps(x, n), p = S1(1.5353362e-4f);
    const float k[6] = {1.3398874e-3f, 9.6184370e-3f, 5.5503324e-2f, 2.4022648e-1f, 6.9314718e-1f, 1.f}; for (int i = 0; i < 6; i++) p = FMA(p, r, S1(k[i])); return _mm512_scalef_ps(p, n); }
static inline V sgn(V r, V y) { return _mm512_castsi512_ps(_mm512_or_si512(_mm512_castps_si512(r), _mm512_and_si512(_mm512_castps_si512(y), _mm512_set1_epi32(0x80000000)))); }
static inline V vtanh(V y) { V e = em2(_mm512_abs_ps(y)), o = S1(1.f); return sgn(_mm512_div_ps(_mm512_sub_ps(o, e), _mm512_add_ps(o, e)), y); }
static inline V vlc(V t) { V q = _mm512_abs_ps(t), e = em2(q), s = _mm512_div_ps(e, _mm512_add_ps(e, S1(2.f))), z = _mm512_mul_ps(s, s), p = S1(2.f / 13); for (int k = 11; k > 0; k -= 2) p = FMA(p, z, S1(2.f / k)); return _mm512_sub_ps(FMA(p, s, q), S1(0.69314718f)); }
static inline V mix(const float *B, const float *b, const float *z) { V s[4] = {LD(b), _mm512_setzero_ps(), _mm512_setzero_ps(), _mm512_setzero_ps()}; for (int f = 0; f < 16; f += 4) for (int g = 0; g < 4; g++) s[g] = FMA(S1(z[f + g]), LD(B + 16 * (f + g)), s[g]); return _mm512_add_ps(_mm512_add_ps(s[0], s[1]), _mm512_add_ps(s[2], s[3])); }
struct P { int N, nl; const float *J, *W, *D2, *B2, *D3, *B3, *a, *c2, *c3, *b2, *b3, *gl; const int *n7, *n5; const int8_t *ep; };
static const int PW = 4, NG = 5;
static inline double wof(double M, int N) { M /= 2. * N; return M * M / .12; }
static inline void coef(const float *a, double w, double *o) { for (int f = 0; f < 16; f++) { double s = 0; for (int p = PW - 1; p >= 0; p--) s = s * w + a[16 * p + f]; o[f] = s; } }
static inline double glob(const float *g, double w) { double s = 0; for (int k = NG - 1; k >= 0; k--) s = (s + g[k]) * w; return s; }
struct G { double a[16], c2[16], c3[16], g; };
static inline void setg(const P &p, double w, G &o) { coef(p.a, w, o.a); coef(p.c2, w, o.c2); if (p.nl > 2) coef(p.c3, w, o.c3); o.g = glob(p.gl, w); }
struct C { std::vector<float> t, u, z2, h2, z3, h3, jx, tn, un, z2n, h2n, z3n, h3n; std::vector<int> m1, m2, m3, l1, l2, l3; int ep = 0, k1, k2, k3; double U[48], dU[48], M, Mn; G g, gn;
    C(int N) : t(16 * N + 16), u(16 * N + 16), z2(16 * N + 16), h2(16 * N + 16), z3(16 * N + 16), h3(16 * N + 16), jx(N), tn(16 * N + 16), un(16 * N + 16), z2n(16 * N + 16), h2n(16 * N + 16), z3n(16 * N + 16), h3n(16 * N + 16), m1(N), m2(N), m3(N), l1(N), l2(N), l3(N) {} };
static void cache(const P &p, const int8_t *x, C &q) { int N = p.N; memset(q.jx.data(), 0, 4 * N);
    for (int R = 0; R < N; R++) { V t = _mm512_setzero_ps(); for (int k = 0; k < 49; k++) { int i = p.n7[R * 49 + k]; if (i < N) t = FMA(S1(x[i]), LD(p.W + 16 * k), t); } ST(&q.t[16 * R], t); ST(&q.u[16 * R], vlc(t)); }
    for (int R = 0; R < N; R++) { V z = _mm512_setzero_ps(); for (int k = 0; k < 25; k++) { int i = p.n5[R * 25 + k]; if (i < N) z = FMA(LD(&q.u[16 * i]), LD(p.D2 + 16 * k), z); } ST(&q.z2[16 * R], z); ST(&q.h2[16 * R], vtanh(mix(p.B2, p.b2 + 16 * R, &q.z2[16 * R]))); }
    if (p.nl > 2) for (int R = 0; R < N; R++) { V z = _mm512_setzero_ps(); for (int k = 0; k < 25; k++) { int i = p.n5[R * 25 + k]; if (i < N) z = FMA(LD(&q.h2[16 * i]), LD(p.D3 + 16 * k), z); } ST(&q.z3[16 * R], z); ST(&q.h3[16 * R], vtanh(mix(p.B3, p.b3 + 16 * R, &q.z3[16 * R]))); }
    for (int j = 0; j < N; j++) for (int i = 0; i < N; i++) q.jx[i] += x[j] * p.J[j * N + i];
    memset(q.U, 0, sizeof q.U); q.M = 0; for (int i = 0; i < N; i++) { q.M += p.ep[i] * x[i]; for (int f = 0; f < 16; f++) { q.U[f] += q.u[16 * i + f]; q.U[16 + f] += q.h2[16 * i + f]; if (p.nl > 2) q.U[32 + f] += q.h3[16 * i + f]; } } setg(p, wof(q.M, N), q.g); }
static inline double hs(const float *w) { double s = 0; for (int i = 0; i < 16; i++) s += w[i]; return s; }
static double total(const P &p, const int8_t *x, const C &q) { double e = q.g.g; for (int i = 0; i < p.N; i++) e += .5 * x[i] * q.jx[i]; for (int f = 0; f < 16; f++) e += q.g.a[f] * q.U[f] + q.g.c2[f] * q.U[16 + f] + (p.nl > 2 ? q.g.c3[f] * q.U[32 + f] : 0.); return e; }
static double dswap(const P &p, const int8_t *x, C &q, int i, int j) { const float mi = -2.f * x[i], mj = -2.f * x[j]; int e = ++q.ep, N = p.N, n1 = 0, n2 = 0, n3 = 0; V s1 = _mm512_setzero_ps(), s2 = s1, s3 = s1; alignas(64) float w[16];
    for (int s : {i, j}) { V mm = S1(s == i ? mi : mj); for (int k = 0; k < 49; k++) { int R = p.n7[s * 49 + k]; if (R >= N) continue; V d = _mm512_mul_ps(mm, LD(p.W + 16 * (48 - k))); float *o = &q.tn[16 * R]; if (q.m1[R] == e) ST(o, _mm512_add_ps(LD(o), d)); else { q.m1[R] = e; q.l1[n1++] = R; ST(o, _mm512_add_ps(LD(&q.t[16 * R]), d)); } } }
    for (int y = 0; y < n1; y++) { int R = q.l1[y]; V u = vlc(LD(&q.tn[16 * R])), d = _mm512_sub_ps(u, LD(&q.u[16 * R])); ST(&q.un[16 * R], u); s1 = _mm512_add_ps(s1, d);
        for (int k = 0; k < 25; k++) { int Q = p.n5[R * 25 + k]; if (Q >= N) continue; V b; if (q.m2[Q] == e) b = LD(&q.z2n[16 * Q]); else { q.m2[Q] = e; q.l2[n2++] = Q; b = LD(&q.z2[16 * Q]); } ST(&q.z2n[16 * Q], FMA(d, LD(p.D2 + 16 * (24 - k)), b)); } }
    for (int y = 0; y < n2; y++) { int R = q.l2[y]; V h = vtanh(mix(p.B2, p.b2 + 16 * R, &q.z2n[16 * R])), d = _mm512_sub_ps(h, LD(&q.h2[16 * R])); ST(&q.h2n[16 * R], h); s2 = _mm512_add_ps(s2, d);
        if (p.nl > 2) for (int k = 0; k < 25; k++) { int Q = p.n5[R * 25 + k]; if (Q >= N) continue; V b; if (q.m3[Q] == e) b = LD(&q.z3n[16 * Q]); else { q.m3[Q] = e; q.l3[n3++] = Q; b = LD(&q.z3[16 * Q]); } ST(&q.z3n[16 * Q], FMA(d, LD(p.D3 + 16 * (24 - k)), b)); } }
    for (int y = 0; y < n3; y++) { int R = q.l3[y]; V h = vtanh(mix(p.B3, p.b3 + 16 * R, &q.z3n[16 * R])); ST(&q.h3n[16 * R], h); s3 = _mm512_add_ps(s3, _mm512_sub_ps(h, LD(&q.h3[16 * R]))); }
    q.k1 = n1; q.k2 = n2; q.k3 = n3; auto sv = [&](V s, int o) { _mm512_store_ps(w, s); for (int f = 0; f < 16; f++) q.dU[o + f] = w[f]; }; sv(s1, 0); sv(s2, 16); sv(s3, 32);
    q.Mn = q.M + mi * p.ep[i] + mj * p.ep[j]; setg(p, wof(q.Mn, N), q.gn); double r = q.gn.g - q.g.g; for (int f = 0; f < 16; f++) r += q.gn.a[f] * q.dU[f] + (q.gn.a[f] - q.g.a[f]) * q.U[f] + q.gn.c2[f] * q.dU[16 + f] + (q.gn.c2[f] - q.g.c2[f]) * q.U[16 + f] + (p.nl > 2 ? q.gn.c3[f] * q.dU[32 + f] + (q.gn.c3[f] - q.g.c3[f]) * q.U[32 + f] : 0.);
    return r + mi * q.jx[i] + mj * q.jx[j] + mi * mj * p.J[i * N + j]; }
static void accept(const P &p, int8_t *x, C &q, int i, int j) { const float mi = -2.f * x[i], mj = -2.f * x[j]; int N = p.N; for (int f = 0; f < 48; f++) q.U[f] += q.dU[f]; q.M = q.Mn; q.g = q.gn; for (int l = 0; l < N; l++) q.jx[l] += mi * p.J[i * N + l] + mj * p.J[j * N + l]; x[i] = -x[i]; x[j] = -x[j];
    auto cp = [&](std::vector<int> &l, int n, std::vector<float> &a, std::vector<float> &b) { for (int y = 0; y < n; y++) memcpy(&a[16 * l[y]], &b[16 * l[y]], 64); };
    cp(q.l1, q.k1, q.t, q.tn); cp(q.l1, q.k1, q.u, q.un); cp(q.l2, q.k2, q.z2, q.z2n); cp(q.l2, q.k2, q.h2, q.h2n); cp(q.l3, q.k3, q.z3, q.z3n); cp(q.l3, q.k3, q.h3, q.h3n); }
static inline uint64_t rn(uint64_t &s) { s ^= s << 13; s ^= s >> 7; s ^= s << 17; return s * 2685821657736338717ULL; }
#define ARGS int N, int nl, const float *J, const float *W, const float *D2, const float *B2, const float *D3, const float *B3, const float *a, const float *c2, const float *c3, const float *b2, const float *b3, const float *gl, const int *n7, const int *n5, const int8_t *ep
#define PP P p{N, nl, J, W, D2, B2, D3, B3, a, c2, c3, b2, b3, gl, n7, n5, ep}
extern "C" {
void sweep(ARGS, int n, int8_t *X, uint64_t *S, int ns, int nb, const int *bd, double *acc) { PP; double A = 0;
#pragma omp parallel for schedule(dynamic, 4) reduction(+ : A)
    for (int z = 0; z < n; z++) { int8_t *x = X + (size_t)z * N; C q(N); cache(p, x, q); uint64_t s = S[z];
        for (int k = 0; k < ns * N; k++) { int e = (rn(s) >> 32) % nb, i = bd[2 * e], j = bd[2 * e + 1]; if (x[i] == x[j]) continue; double d = dswap(p, x, q, i, j); if ((rn(s) >> 11) * 0x1.0p-53 < exp(2 * d)) { A++; accept(p, x, q, i, j); } }
        S[z] = s; }
    *acc = A / ((double)n * ns * N); }
void eloc(ARGS, int n, const int8_t *X, int nb, const int *bd, double *E) { PP;
#pragma omp parallel for schedule(dynamic, 4)
    for (int z = 0; z < n; z++) { const int8_t *x = X + (size_t)z * N; C q(N); cache(p, x, q); double r = 0; for (int e = 0; e < nb; e++) { int i = bd[2 * e], j = bd[2 * e + 1]; r += x[i] == x[j] ? .25 : -.25 - .5 * exp(dswap(p, x, q, i, j)); } E[z] = r; } }
void logpsi(ARGS, int n, const int8_t *X, double *E) { PP;
#pragma omp parallel for schedule(dynamic, 4)
    for (int z = 0; z < n; z++) { const int8_t *x = X + (size_t)z * N; C q(N); cache(p, x, q); E[z] = total(p, x, q); } }
void grads(ARGS, const int *pair, int npair, const int *site, int nsite, int n, const int8_t *X, float *O, int np) { PP;
#pragma omp parallel for schedule(dynamic, 4)
    for (int z = 0; z < n; z++) { const int8_t *x = X + (size_t)z * N; C q(N); cache(p, x, q); float *o = O + (size_t)z * np; memset(o, 0, 4 * (size_t)np); for (int i = 0; i < N; i++) for (int j = i + 1; j < N; j++) o[pair[i * N + j]] += x[i] * x[j];
        float *oW = o + npair, *oD2 = oW + 784, *oB2 = oD2 + 400, *oD3 = oB2 + 256, *oB3 = oD3 + (nl > 2 ? 400 : 0), *oa = oB3 + (nl > 2 ? 256 : 0), *oc2 = oa + 16 * PW, *oc3 = oc2 + 16 * PW, *ob2 = oc3 + (nl > 2 ? 16 * PW : 0), *ob3 = ob2 + 16 * nsite, *og = ob3 + (nl > 2 ? 16 * nsite : 0);
        double w = wof(q.M, N), wp = 1; for (int k = 0; k < PW; k++, wp *= w) for (int f = 0; f < 16; f++) { oa[16 * k + f] = wp * q.U[f]; oc2[16 * k + f] = wp * q.U[16 + f]; if (nl > 2) oc3[16 * k + f] = wp * q.U[32 + f]; } wp = w; for (int k = 0; k < NG; k++, wp *= w) og[k] = wp;
        float fa[16], f2[16], f3[16]; for (int f = 0; f < 16; f++) { fa[f] = q.g.a[f]; f2[f] = q.g.c2[f]; f3[f] = nl > 2 ? q.g.c3[f] : 0; }
        std::vector<float> gu(16 * N), gh(16 * N); for (int R = 0; R < N; R++) { ST(&gu[16 * R], LD(fa)); ST(&gh[16 * R], LD(f2)); }
        auto back = [&](const float *cot, const std::vector<float> &h, const std::vector<float> &zz, const std::vector<float> &in, std::vector<float> &gin, const float *B, const float *D, float *oB, float *oD, float *ob) {      // cot: cotangent of h per site
            for (int R = 0; R < N; R++) { alignas(64) float g[16], y[16]; V hh = LD(&h[16 * R]), s = _mm512_mul_ps(LD(cot + 16 * R), _mm512_fnmadd_ps(hh, hh, S1(1.f))); _mm512_store_ps(g, s); float *bb = ob + 16 * site[R]; ST(bb, _mm512_add_ps(LD(bb), s));
                for (int f = 0; f < 16; f++) { ST(oB + 16 * f, FMA(S1(zz[16 * R + f]), s, LD(oB + 16 * f))); y[f] = _mm512_reduce_add_ps(_mm512_mul_ps(LD(B + 16 * f), s)); }
                V yy = _mm512_load_ps(y); for (int k = 0; k < 25; k++) { int i = p.n5[R * 25 + k]; if (i >= N) continue; ST(oD + 16 * k, FMA(yy, LD(&in[16 * i]), LD(oD + 16 * k))); ST(&gin[16 * i], FMA(yy, LD(D + 16 * k), LD(&gin[16 * i]))); } } };
        if (nl > 2) { std::vector<float> c(16 * N); for (int R = 0; R < N; R++) ST(&c[16 * R], LD(f3)); back(c.data(), q.h3, q.z3, q.h2, gh, B3, D3, oB3, oD3, ob3); }
        back(gh.data(), q.h2, q.z2, q.u, gu, B2, D2, oB2, oD2, ob2);
        for (int R = 0; R < N; R++) { V w = _mm512_mul_ps(LD(&gu[16 * R]), vtanh(LD(&q.t[16 * R]))); for (int k = 0; k < 49; k++) { int i = p.n7[R * 49 + k]; if (i < N) ST(oW + 16 * k, FMA(S1(x[i]), w, LD(oW + 16 * k))); } } }
}
}
