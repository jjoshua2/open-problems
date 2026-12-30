// Open L x L Heisenberg model, positive state after the sublattice sign: sampling with swaps of antiparallel neighbours, local energies, derivatives.
// log psi = 1/2 s.J.s + sum_R [ a(w).u1 + c2(w).h2 + c3(w).h3 ] + sum_k gl_k w^(k+1),  w = (staggered moment per site)^2 / 0.12, a(w) = sum_p a_p w^p (p < 4),
// u1 = log cosh(7x7 filters of s, F1 = 16 V1 of them),  h2 = tanh(b2 + B2.D2*u1),  h3 = tanh(b3 + B3.D3*h2) with F2 = 16 V2 channels;  D = 5x5 per channel, B mixes channels.
// Order of the full arrays: J, W, D2, B2, a, c2, b2, gl, then D3, B3, c3, b3 (nl = 3). grads adds them up into tied numbers.
// g++ -O3 -march=native -ffast-math -fopenmp -shared -fPIC -DV1=4 -DV2=2
#include <immintrin.h>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <vector>
#include <cstdlib>
#include <algorithm>
#include <omp.h>
typedef __m512 V;
#define LD _mm512_loadu_ps
#define ST _mm512_storeu_ps
#define FMA _mm512_fmadd_ps
#define S1 _mm512_set1_ps
static inline V em2(V q) { V x = _mm512_max_ps(_mm512_mul_ps(q, S1(-2.f * 1.44269504f)), S1(-126.f)); V n = _mm512_roundscale_ps(x, 0), r = _mm512_sub_ps(x, n), p = S1(1.5353362e-4f);
    const float k[6] = {1.3398874e-3f, 9.6184370e-3f, 5.5503324e-2f, 2.4022648e-1f, 6.9314718e-1f, 1.f}; for (int i = 0; i < 6; i++) p = FMA(p, r, S1(k[i])); return _mm512_scalef_ps(p, n); }
static inline V rc(V y) { V r = _mm512_rcp14_ps(y); return _mm512_mul_ps(r, _mm512_fnmadd_ps(r, y, S1(2.f))); }
static inline V sgn(V r, V y) { return _mm512_castsi512_ps(_mm512_or_si512(_mm512_castps_si512(r), _mm512_and_si512(_mm512_castps_si512(y), _mm512_set1_epi32(0x80000000)))); }
static inline V vtanh(V y) { V e = em2(_mm512_abs_ps(y)), o = S1(1.f); return sgn(_mm512_mul_ps(_mm512_sub_ps(o, e), rc(_mm512_add_ps(o, e))), y); }
static inline V vlc(V t) { V q = _mm512_abs_ps(t), e = em2(q), s = _mm512_mul_ps(e, rc(_mm512_add_ps(e, S1(2.f)))), z = _mm512_mul_ps(s, s), p = S1(2.f / 13); for (int k = 11; k > 0; k -= 2) p = FMA(p, z, S1(2.f / k)); return _mm512_sub_ps(FMA(p, s, q), S1(0.69314718f)); }

#ifndef V1
#define V1 4
#define V2 2
#endif
static const int F1 = 16 * V1, F2 = 16 * V2, PW = 4, NG = 5;
#define Z0 _mm512_setzero_ps()
#define ADD _mm512_add_ps
#define SUB _mm512_sub_ps
#define MUL _mm512_mul_ps
template <int A> static inline void mixt(const float *B, const float *b, const float *z, float *h) {      // tanh(b + z.B), A inputs, F2 outputs
    for (int o = 0; o < V2; o++) { V s[4] = {LD(b + 16 * o), Z0, Z0, Z0}; const float *Bo = B + 16 * o; for (int f = 0; f < A; f += 4) for (int g = 0; g < 4; g++) s[g] = FMA(S1(z[f + g]), LD(Bo + F2 * (f + g)), s[g]); ST(h + 16 * o, vtanh(ADD(ADD(s[0], s[1]), ADD(s[2], s[3])))); } }
struct P { int N, nl; const float *J, *W, *D2, *B2, *D3, *B3, *a, *c2, *c3, *b2, *b3, *gl; const int *n7, *n5; const int8_t *ep; };
static inline double wof(double M, int N) { M /= 2. * N; return M * M / .12; }
template <int F> static inline void coef(const float *a, double w, double *o) { for (int f = 0; f < F; f++) { double s = 0; for (int p = PW - 1; p >= 0; p--) s = s * w + a[F * p + f]; o[f] = s; } }
static inline double glob(const float *g, double w) { double s = 0; for (int k = NG - 1; k >= 0; k--) s = (s + g[k]) * w; return s; }
static const int NU = F1 + 2 * F2;
struct G { double k[NU], g; };
static inline void setg(const P &p, double w, G &o) { coef<F1>(p.a, w, o.k); coef<F2>(p.c2, w, o.k + F1); if (p.nl > 2) coef<F2>(p.c3, w, o.k + F1 + F2); else for (int f = 0; f < F2; f++) o.k[F1 + F2 + f] = 0; o.g = glob(p.gl, w); }
struct Buf { float *p; Buf(size_t n) { p = (float *)aligned_alloc(64, (n * 4 + 127) / 64 * 64); memset(p, 0, n * 4); } ~Buf() { free(p); } Buf(const Buf &) = delete; };
struct C { Buf t, u, z2, h2, z3, h3, jx, tn, un, z2n, h2n, z3n, h3n; std::vector<int> m1, m2, m3, l1, l2, l3, s1, s2, s3; int ep = 0, k1 = 0, k2 = 0, k3 = 0; double U[NU], dU[NU], M, Mn; G g, gn;
    C(int N) : t(F1 * N), u(F1 * N), z2(F1 * N), h2(F2 * N), z3(F2 * N), h3(F2 * N), jx(N), tn(F1 * 128), un(F1 * 128), z2n(F1 * 256), h2n(F2 * 256), z3n(F2 * 400), h3n(F2 * 400), m1(N), m2(N), m3(N), l1(N), l2(N), l3(N), s1(N), s2(N), s3(N) {} };
static void cache(const P &p, const int8_t *x, C &q) { int N = p.N; memset(q.jx.p, 0, 4 * N);
    for (int R = 0; R < N; R++) for (int v = 0; v < F1; v += 16) { V t = Z0; for (int k = 0; k < 49; k++) { int i = p.n7[R * 49 + k]; if (i < N) t = FMA(S1(x[i]), LD(p.W + F1 * k + v), t); } ST(q.t.p + F1 * R + v, t); ST(q.u.p + F1 * R + v, vlc(t)); }
    for (int R = 0; R < N; R++) { for (int v = 0; v < F1; v += 16) { V z = Z0; for (int k = 0; k < 25; k++) { int i = p.n5[R * 25 + k]; if (i < N) z = FMA(LD(q.u.p + F1 * i + v), LD(p.D2 + F1 * k + v), z); } ST(q.z2.p + F1 * R + v, z); } mixt<F1>(p.B2, p.b2 + F2 * R, q.z2.p + F1 * R, q.h2.p + F2 * R); }
    if (p.nl > 2) for (int R = 0; R < N; R++) { for (int v = 0; v < F2; v += 16) { V z = Z0; for (int k = 0; k < 25; k++) { int i = p.n5[R * 25 + k]; if (i < N) z = FMA(LD(q.h2.p + F2 * i + v), LD(p.D3 + F2 * k + v), z); } ST(q.z3.p + F2 * R + v, z); } mixt<F2>(p.B3, p.b3 + F2 * R, q.z3.p + F2 * R, q.h3.p + F2 * R); }
    for (int j = 0; j < N; j++) for (int i = 0; i < N; i++) q.jx.p[i] += x[j] * p.J[j * N + i];
    memset(q.U, 0, sizeof q.U); q.M = 0; for (int i = 0; i < N; i++) { q.M += p.ep[i] * x[i]; for (int f = 0; f < F1; f++) q.U[f] += q.u.p[F1 * i + f]; for (int f = 0; f < F2; f++) { q.U[F1 + f] += q.h2.p[F2 * i + f]; if (p.nl > 2) q.U[F1 + F2 + f] += q.h3.p[F2 * i + f]; } } setg(p, wof(q.M, N), q.g); }
static double total(const P &p, const int8_t *x, const C &q) { double e = q.g.g; for (int i = 0; i < p.N; i++) e += .5 * x[i] * q.jx.p[i]; for (int f = 0; f < NU; f++) e += q.g.k[f] * q.U[f]; return e; }
static double dswap(const P &p, const int8_t *x, C &q, int i, int j) { const float mi = -2.f * x[i], mj = -2.f * x[j]; int e = ++q.ep, N = p.N, n1 = 0, n2 = 0, n3 = 0; alignas(64) float s[NU]; memset(s, 0, sizeof s);
    for (int S : {i, j}) { V mm = S1(S == i ? mi : mj); for (int k = 0; k < 49; k++) { int R = p.n7[S * 49 + k]; if (R >= N) continue; const float *w = p.W + F1 * (48 - k), *b; if (q.m1[R] != e) { q.m1[R] = e; q.s1[R] = n1; q.l1[n1++] = R; b = q.t.p + F1 * R; } else b = q.tn.p + F1 * q.s1[R]; float *o = q.tn.p + F1 * q.s1[R]; for (int v = 0; v < F1; v += 16) ST(o + v, FMA(mm, LD(w + v), LD(b + v))); } }
    for (int y = 0; y < n1; y++) { int R = q.l1[y]; V d[V1]; for (int v = 0; v < V1; v++) { V u = vlc(LD(q.tn.p + F1 * y + 16 * v)); d[v] = SUB(u, LD(q.u.p + F1 * R + 16 * v)); ST(q.un.p + F1 * y + 16 * v, u); ST(s + 16 * v, ADD(LD(s + 16 * v), d[v])); }
        for (int k = 0; k < 25; k++) { int Q = p.n5[R * 25 + k]; if (Q >= N) continue; const float *b = 0, *D = p.D2 + F1 * (24 - k); if (q.m2[Q] != e) { q.m2[Q] = e; q.s2[Q] = n2; q.l2[n2++] = Q; b = q.z2.p + F1 * Q; } float *o = q.z2n.p + F1 * q.s2[Q]; if (!b) b = o; for (int v = 0; v < V1; v++) ST(o + 16 * v, FMA(d[v], LD(D + 16 * v), LD(b + 16 * v))); } }
    for (int y = 0; y < n2; y++) { int R = q.l2[y]; V d[V2]; float *h = q.h2n.p + F2 * y, *so = s + F1; mixt<F1>(p.B2, p.b2 + F2 * R, q.z2n.p + F1 * y, h); for (int v = 0; v < V2; v++) { d[v] = SUB(LD(h + 16 * v), LD(q.h2.p + F2 * R + 16 * v)); ST(so + 16 * v, ADD(LD(so + 16 * v), d[v])); }
        if (p.nl > 2) for (int k = 0; k < 25; k++) { int Q = p.n5[R * 25 + k]; if (Q >= N) continue; const float *b = 0, *D = p.D3 + F2 * (24 - k); if (q.m3[Q] != e) { q.m3[Q] = e; q.s3[Q] = n3; q.l3[n3++] = Q; b = q.z3.p + F2 * Q; } float *o = q.z3n.p + F2 * q.s3[Q]; if (!b) b = o; for (int v = 0; v < V2; v++) ST(o + 16 * v, FMA(d[v], LD(D + 16 * v), LD(b + 16 * v))); } }
    for (int y = 0; y < n3; y++) { int R = q.l3[y]; float *h = q.h3n.p + F2 * y, *so = s + F1 + F2; mixt<F2>(p.B3, p.b3 + F2 * R, q.z3n.p + F2 * y, h); for (int v = 0; v < F2; v += 16) ST(so + v, ADD(LD(so + v), SUB(LD(h + v), LD(q.h3.p + F2 * R + v)))); }
    q.k1 = n1; q.k2 = n2; q.k3 = n3; q.Mn = q.M + mi * p.ep[i] + mj * p.ep[j]; setg(p, wof(q.Mn, N), q.gn); double r = q.gn.g - q.g.g; for (int f = 0; f < NU; f++) { q.dU[f] = s[f]; r += q.gn.k[f] * s[f] + (q.gn.k[f] - q.g.k[f]) * q.U[f]; }
    return r + mi * q.jx.p[i] + mj * q.jx.p[j] + mi * mj * p.J[i * N + j]; }
static void accept(const P &p, int8_t *x, C &q, int i, int j) { const float mi = -2.f * x[i], mj = -2.f * x[j]; int N = p.N; for (int f = 0; f < NU; f++) q.U[f] += q.dU[f]; q.M = q.Mn; q.g = q.gn; for (int l = 0; l < N; l++) q.jx.p[l] += mi * p.J[i * N + l] + mj * p.J[j * N + l]; x[i] = -x[i]; x[j] = -x[j];
    auto cp = [&](std::vector<int> &l, int n, Buf &a, Buf &b, int F) { for (int y = 0; y < n; y++) memcpy(a.p + F * l[y], b.p + F * y, 4 * F); };
    cp(q.l1, q.k1, q.t, q.tn, F1); cp(q.l1, q.k1, q.u, q.un, F1); cp(q.l2, q.k2, q.z2, q.z2n, F1); cp(q.l2, q.k2, q.h2, q.h2n, F2); cp(q.l3, q.k3, q.z3, q.z3n, F2); cp(q.l3, q.k3, q.h3, q.h3n, F2); }
static inline uint64_t rn(uint64_t &s) { s ^= s << 13; s ^= s >> 7; s ^= s << 17; return s * 2685821657736338717ULL; }
#define ARGS int N, int nl, const float *J, const float *W, const float *D2, const float *B2, const float *D3, const float *B3, const float *a, const float *c2, const float *c3, const float *b2, const float *b3, const float *gl, const int *n7, const int *n5, const int8_t *ep
#define PP P p{N, nl, J, W, D2, B2, D3, B3, a, c2, c3, b2, b3, gl, n7, n5, ep}
template <int A> static void back(const P &p, const float *cot, const float *h, const float *zz, const float *in, float *gin, const float *B, const float *D, float *oB, float *oD, float *ob, const int *site) {
    for (int R = 0; R < p.N; R++) { alignas(64) float g[F2], y[A]; float *bb = ob + F2 * site[R]; for (int v = 0; v < F2; v += 16) { V hh = LD(h + F2 * R + v), s = MUL(LD(cot + F2 * R + v), _mm512_fnmadd_ps(hh, hh, S1(1.f))); ST(g + v, s); ST(bb + v, ADD(LD(bb + v), s)); }
        for (int f = 0; f < A; f++) { V q = S1(zz[A * R + f]), r = Z0; for (int v = 0; v < F2; v += 16) { V s = LD(g + v); ST(oB + F2 * f + v, FMA(q, s, LD(oB + F2 * f + v))); r = FMA(LD(B + F2 * f + v), s, r); } y[f] = _mm512_reduce_add_ps(r); }
        for (int k = 0; k < 25; k++) { int i = p.n5[R * 25 + k]; if (i < p.N) for (int v = 0; v < A; v += 16) { V yy = LD(y + v); ST(oD + A * k + v, FMA(yy, LD(in + A * i + v), LD(oD + A * k + v))); ST(gin + A * i + v, FMA(yy, LD(D + A * k + v), LD(gin + A * i + v))); } } } }
extern "C" {
void sizes(int *o) { o[0] = F1; o[1] = F2; }
void sweep(ARGS, int n, int8_t *X, uint64_t *S, int ns, int nb, const int *bd, double *acc) { PP; double A = 0;
#pragma omp parallel reduction(+ : A)
    { C q(N);
#pragma omp for schedule(dynamic, 4)
    for (int z = 0; z < n; z++) { int8_t *x = X + (size_t)z * N; cache(p, x, q); uint64_t s = S[z]; int e = (rn(s) >> 32) % nb;      // bonds in lattice order from a random one, so that the memory in use stays small
        for (int k = 0; k < ns * N; k++) { if (++e >= nb) e = 0; int i = bd[2 * e], j = bd[2 * e + 1]; if (x[i] == x[j]) continue; double d = dswap(p, x, q, i, j); if ((rn(s) >> 11) * 0x1.0p-53 < exp(2 * d)) { A++; accept(p, x, q, i, j); } }
        S[z] = s; } }
    *acc = A / ((double)n * ns * N); }
void eloc(ARGS, int n, const int8_t *X, int nb, const int *bd, double *E) { PP;
#pragma omp parallel
    { C q(N);
#pragma omp for schedule(dynamic, 4)
    for (int z = 0; z < n; z++) { const int8_t *x = X + (size_t)z * N; cache(p, x, q); double r = 0; for (int e = 0; e < nb; e++) { int i = bd[2 * e], j = bd[2 * e + 1]; r += x[i] == x[j] ? .25 : -.25 - .5 * exp(dswap(p, x, q, i, j)); } E[z] = r; } } }
void logpsi(ARGS, int n, const int8_t *X, double *E) { PP;
#pragma omp parallel
    { C q(N);
#pragma omp for schedule(dynamic, 4)
    for (int z = 0; z < n; z++) { const int8_t *x = X + (size_t)z * N; cache(p, x, q); E[z] = total(p, x, q); } } }
void grads(ARGS, const int *pair, int npair, const int *site, int nsite, const int *tie, int nfull, int n, const int8_t *X, float *O, int np) { PP;
#pragma omp parallel
    { C q(N); Buf ful(nfull), gu(F1 * N), gh(F2 * N), gc(F2 * N); std::vector<double> acc(np);
#pragma omp for schedule(dynamic, 4)
    for (int z = 0; z < n; z++) { const int8_t *x = X + (size_t)z * N; cache(p, x, q); float *o = ful.p; memset(o, 0, 4 * (size_t)nfull); for (int i = 0; i < N; i++) for (int j = i + 1; j < N; j++) o[pair[i * N + j]] += x[i] * x[j];
        float *oW = o + npair, *oD2 = oW + 49 * F1, *oB2 = oD2 + 25 * F1, *oa = oB2 + F1 * F2, *oc2 = oa + F1 * PW, *ob2 = oc2 + F2 * PW, *og = ob2 + F2 * nsite, *oD3 = og + NG, *oB3 = oD3 + 25 * F2, *oc3 = oB3 + F2 * F2, *ob3 = oc3 + F2 * PW;
        double w = wof(q.M, N), wp = 1; for (int k = 0; k < PW; k++, wp *= w) { for (int f = 0; f < F1; f++) oa[F1 * k + f] = wp * q.U[f]; for (int f = 0; f < F2; f++) { oc2[F2 * k + f] = wp * q.U[F1 + f]; if (nl > 2) oc3[F2 * k + f] = wp * q.U[F1 + F2 + f]; } } wp = w; for (int k = 0; k < NG; k++, wp *= w) og[k] = wp;
        for (int R = 0; R < N; R++) { for (int f = 0; f < F1; f++) gu.p[F1 * R + f] = q.g.k[f]; for (int f = 0; f < F2; f++) { gh.p[F2 * R + f] = q.g.k[F1 + f]; gc.p[F2 * R + f] = q.g.k[F1 + F2 + f]; } }
        if (nl > 2) back<F2>(p, gc.p, q.h3.p, q.z3.p, q.h2.p, gh.p, B3, D3, oB3, oD3, ob3, site);
        back<F1>(p, gh.p, q.h2.p, q.z2.p, q.u.p, gu.p, B2, D2, oB2, oD2, ob2, site);
        for (int R = 0; R < N; R++) for (int v = 0; v < F1; v += 16) { V g = MUL(LD(gu.p + F1 * R + v), vtanh(LD(q.t.p + F1 * R + v))); for (int k = 0; k < 49; k++) { int i = p.n7[R * 49 + k]; if (i < N) ST(oW + F1 * k + v, FMA(S1(x[i]), g, LD(oW + F1 * k + v))); } }
        std::fill(acc.begin(), acc.end(), 0.); for (int k = 0; k < nfull; k++) acc[tie[k]] += o[k]; float *r = O + (size_t)z * np; for (int k = 0; k < np; k++) r[k] = acc[k]; } }
}
}
