// AVX-512 path, single precision; every configuration is handled by one thread and its value does not depend on the batch
#define DFLOAT
#include "engine.cpp"
namespace {
struct Tab { int H = 0, Z = 0; float *w = nullptr, *v = nullptr, *ep = nullptr, *em = nullptr, *c = nullptr; };   // ep, em: exp(+-4 W), c[i][j] = exp(-4 v_ij + 2 sum_h (W_hi - W_hj))
    // sums over 4 sites: w[16 groups][16 patterns][H], v[16][16][64]
struct Fast { EF *e; vector<Tab> t; vector<u64> mv; };
inline __m512 expneg(__m512 x) {   // exp(x), x <= 0
  x = _mm512_max_ps(x, _mm512_set1_ps(-87)); __m512 n = _mm512_roundscale_ps(_mm512_mul_ps(x, _mm512_set1_ps(1.44269504f)), 0); __m512 r = _mm512_fnmadd_ps(n, _mm512_set1_ps(0.693359375f), x); r = _mm512_fnmadd_ps(n, _mm512_set1_ps(-2.12194440e-4f), r);
  __m512 p = _mm512_set1_ps(1.9875691500e-4f); p = _mm512_fmadd_ps(p, r, _mm512_set1_ps(1.3981999507e-3f)); p = _mm512_fmadd_ps(p, r, _mm512_set1_ps(8.3334519073e-3f)); p = _mm512_fmadd_ps(p, r, _mm512_set1_ps(4.1665795894e-2f)); p = _mm512_fmadd_ps(p, r, _mm512_set1_ps(1.6666665459e-1f)); p = _mm512_fmadd_ps(p, r, _mm512_set1_ps(5.0000001201e-1f));
  __m512 r2 = _mm512_mul_ps(r, r); p = _mm512_add_ps(_mm512_fmadd_ps(p, r2, r), _mm512_set1_ps(1)); return _mm512_scalef_ps(p, n); }
struct Col { __m512i i0, i1; __mmask16 m0, m1; };   // the 32 columns of a mask
inline Col cols(u64 m) { alignas(64) int32_t c[N + 16]; int n = 0; while (m) { c[n++] = __builtin_ctzll(m); m &= m - 1; } Col r; r.i0 = _mm512_load_si512(c); r.i1 = _mm512_load_si512(c + 16); const __m512i t = _mm512_set1_epi32(32); r.m0 = _mm512_test_epi32_mask(r.i0, t); r.m1 = _mm512_test_epi32_mask(r.i1, t); return r; }
inline void take(const float (*T)[N], u64 mr, const Col &c, float (*o)[NH]) { for (int a = 0; mr; a++) { const float *w = T[__builtin_ctzll(mr)]; mr &= mr - 1; __m512 w0 = _mm512_load_ps(w), w1 = _mm512_load_ps(w + 16), w2 = _mm512_load_ps(w + 32), w3 = _mm512_load_ps(w + 48);
    _mm512_store_ps(o[a], _mm512_mask_mov_ps(_mm512_permutex2var_ps(w0, c.i0, w1), c.m0, _mm512_permutex2var_ps(w2, c.i0, w3))); _mm512_store_ps(o[a] + 16, _mm512_mask_mov_ps(_mm512_permutex2var_ps(w0, c.i1, w1), c.m1, _mm512_permutex2var_ps(w2, c.i1, w3))); } }
inline void det32f(float A[NH][NH], double &ld, double &sg) {   // log|det| and sign, pivot chosen along the row
  int p[NH]; double det = 1; uint32_t fr = 0xffffffffu; const __m512 ab = _mm512_castsi512_ps(_mm512_set1_epi32(0x7fffffff));
  for (int k = 0; k < NH; k++) {
    __m512 r0 = _mm512_load_ps(A[k]), r1 = _mm512_load_ps(A[k] + 16), a0 = _mm512_maskz_and_ps((__mmask16)fr, r0, ab), a1 = _mm512_maskz_and_ps((__mmask16)(fr >> 16), r1, ab);
    __m512 mm = _mm512_set1_ps(_mm512_reduce_max_ps(_mm512_max_ps(a0, a1))); uint32_t eq = ((uint32_t)_mm512_cmpeq_ps_mask(a0, mm) | ((uint32_t)_mm512_cmpeq_ps_mask(a1, mm) << 16)) & fr;
    int c = __builtin_ctz(eq ? eq : fr); p[k] = c; fr &= ~(1u << c); float d = A[k][c]; if (std::fabs(d) < 1e-25f) d = d < 0 ? -1e-25f : 1e-25f; det *= d; __m512 mi = _mm512_set1_ps(-1.0f / d); r0 = _mm512_mul_ps(r0, mi); r1 = _mm512_mul_ps(r1, mi);
    for (int i = k + 1; i < NH; i++) { __m512 t = _mm512_set1_ps(A[i][c]); _mm512_store_ps(A[i], _mm512_fmadd_ps(t, r0, _mm512_load_ps(A[i]))); _mm512_store_ps(A[i] + 16, _mm512_fmadd_ps(t, r1, _mm512_load_ps(A[i] + 16))); }
  }
  uint32_t seen = 0; int odd = 0; for (int k = 0; k < NH; k++) if (!(seen >> k & 1)) { int c = k, len = 0; while (!(seen >> c & 1)) { seen |= 1u << c; c = p[c]; len++; } odd ^= (len - 1) & 1; }
  if (odd) det = -det; ld = std::log(std::fabs(det)); sg = det < 0 ? -1 : 1;
}
// Jastrow field h, exponent of the neural part, and (P != 0) 1 / (1 + exp(-2 theta))
inline double neural(const Tab &T, u64 mu, float *h, float *P) {
  __m512 s[4]; for (int z = 0; z < 4; z++) s[z] = _mm512_setzero_ps(); for (int q = 0; q < 16; q++) { const float *r = T.v + (size_t(q) * 16 + (mu >> (4 * q) & 15)) * N; for (int z = 0; z < 4; z++) s[z] = _mm512_add_ps(s[z], _mm512_load_ps(r + 16 * z)); }
  float jas = 0; for (int z = 0; z < 4; z++) { _mm512_store_ps(h + 16 * z, s[z]); jas += _mm512_reduce_add_ps(_mm512_mask_sub_ps(s[z], (__mmask16)(~mu >> (16 * z)), _mm512_setzero_ps(), s[z])); }
  double lc = 0, pr = 1; const __m512 ab = _mm512_castsi512_ps(_mm512_set1_epi32(0x7fffffff)), one = _mm512_set1_ps(1), m2 = _mm512_set1_ps(-2); const float *r[16]; for (int q = 0; q < 16; q++) r[q] = T.w + (size_t(q) * 16 + (mu >> (4 * q) & 15)) * T.H;
  for (int m = 0; m < T.H; m += 64) { __m512 x[4]; int nz = std::min(4, (T.H - m) / 16); for (int z = 0; z < nz; z++) x[z] = _mm512_load_ps(r[0] + m + 16 * z); for (int q = 1; q < 16; q++) for (int z = 0; z < nz; z++) x[z] = _mm512_add_ps(x[z], _mm512_load_ps(r[q] + m + 16 * z));
    __m512 pp = one, la = _mm512_setzero_ps(); for (int z = 0; z < nz; z++) { __m512 t = _mm512_and_ps(x[z], ab), y = _mm512_add_ps(one, expneg(_mm512_mul_ps(m2, t))); la = _mm512_add_ps(la, t); pp = _mm512_mul_ps(pp, y);
      if (P) { __m512 q = _mm512_div_ps(one, y); _mm512_store_ps(P + m + 16 * z, _mm512_mask_sub_ps(q, _mm512_cmp_ps_mask(x[z], _mm512_setzero_ps(), _CMP_LT_OQ), one, q)); } }
    lc += _mm512_reduce_add_ps(la); pr *= _mm512_reduce_mul_ps(pp); if (pr > 1e200) { lc += std::log(pr); pr = 1; } }
  return lc + std::log(pr) + 0.5 * jas;
}
struct Bd { int na = 0; uint8_t i[256], j[256], t[256]; double diag[2] = {0, 0}; };   // antiparallel bonds sorted by the up site; t = 0: nearest, 1: next-nearest neighbours
// Matrices that are nearly singular lose digits in the ratios: |A / psi| * max|inverse|^2 > THR marks an image whose determinants are done again in double precision
static const double THR = 1;
inline float maxabs(const float A[NH][NH]) { __m512 m = _mm512_setzero_ps(); for (int b = 0; b < NH; b++) m = _mm512_max_ps(m, _mm512_max_ps(_mm512_abs_ps(_mm512_load_ps(A[b])), _mm512_abs_ps(_mm512_load_ps(A[b] + 16)))); return _mm512_reduce_max_ps(m); }
struct TabD { double ld, sg; alignas(64) double iv[NH][NH], V[NH][NH], Q[NH][NH], R[NH][NH]; };
void tableau(const Comp<float> &C, u64 mu, TabD &t) { int u[NH], d[NH]; { u64 m = mu; for (int a = 0; a < NH; a++) { u[a] = __builtin_ctzll(m); m &= m - 1; } m = ~mu; for (int b = 0; b < NH; b++) { d[b] = __builtin_ctzll(m); m &= m - 1; } }
  for (int a = 0; a < NH; a++) for (int b = 0; b < NH; b++) t.iv[a][b] = C.f[u[a]][d[b]]; inv32d(t.iv, t.ld, t.sg);
  for (int b = 0; b < NH; b++) { for (int a = 0; a < NH; a++) t.V[b][a] = t.Q[b][a] = 0; for (int k = 0; k < NH; k++) { double x = C.f[d[b]][d[k]], y = t.iv[b][k]; for (int a = 0; a < NH; a++) { t.V[b][a] += x * t.iv[k][a]; t.Q[b][a] += y * double(C.f[u[k]][u[a]]); } } }
  for (int b = 0; b < NH; b++) { for (int a = 0; a < NH; a++) t.R[b][a] = -double(C.f[d[b]][u[a]]); for (int k = 0; k < NH; k++) { double x = t.V[b][k]; for (int a = 0; a < NH; a++) t.R[b][a] += x * double(C.f[u[k]][u[a]]); } } }
// log amplitude and sign of one image, and the off-diagonal part of its local energy
inline void offdiag(const Comp<float> &C, const Tab &T, const uint8_t *pm, u64 mu, const Bd &B, double &la, double &sg, double *off, float &mi, const TabD *td = nullptr) {
  const u64 md = ~mu; const int H = C.H; alignas(64) float iv[NH][NH], Fuu[NH][NH], Fdd[NH][NH], V[NH][NH], h[N], P[1024], Q[1024], eu[N], ed[N], PI[1024]; uint8_t ru[N], rd[N]; double ld; const Col cu = cols(mu), cd = cols(md); const __m512 one = _mm512_set1_ps(1);
  take(C.f, mu, cd, iv); inv32f(iv, ld, sg); mi = maxabs(iv); if (td) { ld = td->ld; sg = td->sg; } if (__builtin_popcountll(mu & 0xAAAAAAAAAAAAAAAAull) & 1) sg = -sg; la = ld + neural(T, mu, h, P); { u64 m = mu; for (int a = 0; a < NH; a++) { ru[__builtin_ctzll(m)] = a; m &= m - 1; } m = md; for (int b = 0; b < NH; b++) { rd[__builtin_ctzll(m)] = b; m &= m - 1; } }
  take(C.f, mu, cu, Fuu); take(C.f, md, cd, Fdd); for (int m = 0; m < H; m += 16) _mm512_store_ps(Q + m, _mm512_sub_ps(one, _mm512_load_ps(P + m)));
  for (int b = 0; b < NH; b += 4) { __m512 a[4][2]; for (int q = 0; q < 4; q++) a[q][0] = a[q][1] = _mm512_setzero_ps();
    for (int y = 0; y < NH; y++) { __m512 r0 = _mm512_load_ps(iv[y]), r1 = _mm512_load_ps(iv[y] + 16); for (int q = 0; q < 4; q++) { __m512 x = _mm512_set1_ps(Fdd[b + q][y]); a[q][0] = _mm512_fmadd_ps(x, r0, a[q][0]); a[q][1] = _mm512_fmadd_ps(x, r1, a[q][1]); } }
    for (int q = 0; q < 4; q++) { _mm512_store_ps(V[b + q], a[q][0]); _mm512_store_ps(V[b + q] + 16, a[q][1]); } }
  for (int z = 0; z < 4; z++) { __m512 y = _mm512_mul_ps(_mm512_load_ps(h + 16 * z), _mm512_set1_ps(2)); __m512 t = expneg(_mm512_sub_ps(_mm512_setzero_ps(), _mm512_abs_ps(y))), u = _mm512_div_ps(one, t); __mmask16 ng = _mm512_cmp_ps_mask(y, _mm512_setzero_ps(), _CMP_LT_OQ); _mm512_store_ps(ed + 16 * z, _mm512_mask_mov_ps(u, ng, t)); _mm512_store_ps(eu + 16 * z, _mm512_mask_mov_ps(t, ng, u)); }
  int last = -1; off[0] = off[1] = 0;
  for (int z = 0; z < B.na; z++) {
    int i = pm[B.i[z]], j = pm[B.j[z]], a = ru[i], b = rd[j]; __m512 q0 = _mm512_load_ps(Fuu[a]), q1 = _mm512_load_ps(Fuu[a] + 16);
    __m128 r = reduce2(_mm512_fmadd_ps(_mm512_load_ps(V[b]), q0, _mm512_mul_ps(_mm512_load_ps(V[b] + 16), q1)), _mm512_fmadd_ps(_mm512_load_ps(iv[b]), q0, _mm512_mul_ps(_mm512_load_ps(iv[b] + 16), q1)));
    float vq = _mm_cvtss_f32(r), cb = _mm_cvtss_f32(_mm_shuffle_ps(r, r, 1)), det = V[b][a] * cb + iv[b][a] * (C.f[i][j] - vq), fac = eu[i] * ed[j] * T.c[i * N + j]; if (td) det = td->V[b][a] * td->Q[b][a] - td->iv[b][a] * td->R[b][a];
    if (i != last) { last = i; const float *em = T.em + i * H; for (int m = 0; m < H; m += 16) _mm512_store_ps(PI + m, _mm512_mul_ps(_mm512_load_ps(P + m), _mm512_load_ps(em + m))); }
    const float *ep = T.ep + j * H; __m512 ac = one, ad = one; int m = 0;
    for (; m + 32 <= H; m += 32) { ac = _mm512_mul_ps(ac, _mm512_fmadd_ps(_mm512_load_ps(PI + m), _mm512_load_ps(ep + m), _mm512_load_ps(Q + m))); ad = _mm512_mul_ps(ad, _mm512_fmadd_ps(_mm512_load_ps(PI + m + 16), _mm512_load_ps(ep + m + 16), _mm512_load_ps(Q + m + 16))); }
    for (; m < H; m += 16) ac = _mm512_mul_ps(ac, _mm512_fmadd_ps(_mm512_load_ps(PI + m), _mm512_load_ps(ep + m), _mm512_load_ps(Q + m)));
    off[B.t[z]] -= 2 * double(det * fac * _mm512_reduce_mul_ps(_mm512_mul_ps(ac, ad)));
  }
}
// log|psi|, sign, and (step) the parts of the local energy e = u0 + u1 + J2 (u2 + u3): exchange and Ising part of the
// nearest neighbours (u0, u1) and of the next-nearest neighbours (u2, u3)
void one(const Fast &F, u64 up, bool step, double &la, double &sg, double *u) {
  EF *e = F.e; static thread_local vector<double> l, s, o; static thread_local vector<float> mv; static thread_local vector<u64> mus; l.resize(e->nimg); s.resize(e->nimg); o.resize(2 * e->nimg); mv.resize(e->nimg); mus.resize(e->nimg); double mx = -1e300; Bd B;
  if (step) { int cnt[N + 1] = {0}, na = 0, ii[256], jj[256], bi[256]; for (int b = 0; b < 256; b++) { int i = e->bonds[b].i, j = e->bonds[b].j, t = e->J[b] == e->J[0] ? 0 : 1; int si = up >> i & 1, sj = up >> j & 1; if (si == sj) B.diag[t] += 1; else { B.diag[t] -= 1; bi[na] = t; ii[na] = si ? i : j; jj[na++] = si ? j : i; } }
    for (int t = 0; t < na; t++) cnt[ii[t] + 1]++; for (int i = 0; i < N; i++) cnt[i + 1] += cnt[i]; for (int t = 0; t < na; t++) { int p = cnt[ii[t]]++; B.i[p] = ii[t]; B.j[p] = jj[t]; B.t[p] = bi[t]; } B.na = na; }
  for (int k = 0; k < e->K; k++) { const Comp<float> &C = *e->c[k]; for (int g = 0; g < C.G; g++) { int q = e->off[k] + g; u64 mu = 0; const u64 *M = &F.mv[size_t(q) * 256]; for (int z = 0; z < 16; z++) mu |= M[z * 16 + (up >> (4 * z) & 15)];
      if (step) offdiag(C, F.t[k], &C.perm[g * N], mu, B, l[q], s[q], &o[2 * q], mv[q]), mus[q] = mu;
      else { alignas(64) float A[NH][NH], h[N]; double ld, sn; take(C.f, mu, cols(~mu), A); det32f(A, ld, sn); if (__builtin_popcountll(mu & 0xAAAAAAAAAAAAAAAAull) & 1) sn = -sn; l[q] = ld + neural(F.t[k], mu, h, nullptr); s[q] = sn; }
      mx = std::max(mx, l[q]); } }
  if (step) { double t = 0; for (int q = 0; q < e->nimg; q++) t += s[q] * std::exp(l[q] - mx); t = std::fabs(t); static thread_local TabD td;
    for (int k = 0; k < e->K; k++) for (int g = 0; g < e->c[k]->G; g++) { int q = e->off[k] + g; if (std::exp(l[q] - mx) * mv[q] * mv[q] > THR * t) { tableau(*e->c[k], mus[q], td); float c; offdiag(*e->c[k], F.t[k], &e->c[k]->perm[g * N], mus[q], B, l[q], s[q], &o[2 * q], c, &td); } } }
  double tot = 0, o0 = 0, o1 = 0; for (int q = 0; q < e->nimg; q++) { double A = s[q] * std::exp(l[q] - mx); tot += A; if (step) { o0 += A * o[2 * q]; o1 += A * o[2 * q + 1]; } } la = mx + std::log(std::fabs(tot)); sg = tot < 0 ? -1 : 1; if (step) { u[0] = o0 / tot; u[1] = B.diag[0]; u[2] = o1 / tot; u[3] = B.diag[1]; }
}
}
extern "C" {
void *fast_new(int K, const int *G, const int *H, const uint8_t *perms, const double *J12) { Fast *F = new Fast; F->e = mk<float>(K, G, H, perms, J12); F->t.resize(K); F->mv.assign(size_t(F->e->nimg) * 256, 0);
  for (int q = 0; q < F->e->nimg; q++) for (int z = 0; z < 16; z++) for (int p = 0; p < 16; p++) { u64 m = 0; for (int b = 0; b < 4; b++) if (p >> b & 1) m |= 1ull << perms[size_t(q) * N + 4 * z + b]; F->mv[size_t(q) * 256 + z * 16 + p] = m; } return F; }
void fast_set(void *p, int k, const double *f, const double *v, const double *W) { Fast *F = (Fast *)p; setc<float>(F->e, k, f, v, W); Tab &T = F->t[k]; const Comp<float> &C = *F->e->c[k]; T.H = C.H; if (!T.w) { T.w = (float *)aligned_alloc(64, sizeof(float) * 256 * (T.H + 16)); T.v = (float *)aligned_alloc(64, sizeof(float) * 256 * N); T.ep = (float *)aligned_alloc(64, sizeof(float) * N * (T.H + 16)); T.em = (float *)aligned_alloc(64, sizeof(float) * N * (T.H + 16)); T.c = (float *)aligned_alloc(64, sizeof(float) * N * N); }
  for (int i = 0; i < N; i++) for (int m = 0; m < T.H; m++) { T.ep[i * T.H + m] = std::exp(4 * W[m * N + i]); T.em[i * T.H + m] = std::exp(-4 * W[m * N + i]); }
  for (int i = 0; i < N; i++) for (int j = 0; j < N; j++) { double t = i == j ? 0 : -4 * v[i * N + j]; for (int m = 0; m < T.H; m++) t += 2 * (W[m * N + i] - W[m * N + j]); T.c[i * N + j] = std::exp(t); }
  for (int z = 0; z < 16; z++) for (int q = 0; q < 16; q++) { for (int m = 0; m < T.H; m++) { double s = 0; for (int b = 0; b < 4; b++) s += (q >> b & 1 ? 1 : -1) * double(C.W[(4 * z + b) * T.H + m]); T.w[(size_t(z) * 16 + q) * T.H + m] = s; }
      for (int i = 0; i < N; i++) { double s = 0; for (int b = 0; b < 4; b++) s += (q >> b & 1 ? 1 : -1) * double(C.v[4 * z + b][i]); T.v[(size_t(z) * 16 + q) * N + i] = s; } } }
// log|phi| and sign of phi = psi (1 - a (e - m)); a = 0 gives psi
void fast_run(void *p, int n, const uint64_t *conf, double a, double m, double *la, double *sg) {
#pragma omp parallel for schedule(dynamic, 1)
  for (int q = 0; q < n; q++) { double u[4]; one(*(Fast *)p, conf[q], a != 0, la[q], sg[q], u); if (a != 0) { double r = 1 - a * (u[0] + u[1] + ((Fast *)p)->e->J.back() * (u[2] + u[3]) - m); la[q] += std::log(std::fabs(r)); if (r < 0) sg[q] = -sg[q]; } }
}
}
