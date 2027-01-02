// Fast engine for one cell: Hubbard, 8x8 with open edges, N = 56 electrons.
//   psi(x) = sum_images chi_g psi_g(g x) over the images of one or two parameter sets,  psi_g(x) = J(x) det[ B(x) E(x) Phi ] ( c0 + sum over bonds of C[class][states][m] * minor_m(X_bond) )
// B: outer hopping (dense table + part conditioned on both ends), E: field, spin mixing and inner hopping conditioned on the site and its four neighbours (state 4 = no neighbour),
// X_bond: 4 x 4 block of G = b T R g on the bond (rows: annihilators, columns: creators), all 16 entries and 36 two by two minors.
// Low-rank updates: R' = R + U V, S = 1 + V T U, T' = T - T U S^-1 V T, G' = G + (b T U) S^-1 V Q, Q = g - T R g, Q' = Q - T U S^-1 V Q.
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#include <algorithm>
#include <memory>
#include <omp.h>
#ifndef NEL
#define NEL 56
#endif
constexpr int LX = 8, LY = 8, L = LX * LY, C = 2 * L, N = NEL, NP = 64, NV = C - N, NM = 52, NT = 2500, MX = 32, PAD = 8, GS = L + 2 * PAD, AS = C + 2 * PAD;
typedef int64_t I;
extern "C" {
void scipy_cblas_dgemm64_(int, int, int, I, I, I, double, const double*, I, const double*, I, double, double*, I);
void scipy_dgetrf_64_(const I*, const I*, double*, const I*, I*, I*);
void scipy_dgetri_64_(const I*, double*, const I*, const I*, double*, const I*, I*);
void scipy_openblas_set_num_threads64_(int);
}
static inline void gemm(int ta, int tb, I m, I n, I k, double a, const double* A, I la, const double* B, I lb, double b, double* C_, I lc) { scipy_cblas_dgemm64_(101, ta ? 112 : 111, tb ? 112 : 111, m, n, k, a, A, la, B, lb, b, C_, lc); }
struct Rng { uint64_t s[4]; static uint64_t rotl(uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
  uint64_t next() { uint64_t a = rotl(s[1] * 5, 7) * 9, t = s[1] << 17; s[2] ^= s[0]; s[3] ^= s[1]; s[1] ^= s[2]; s[0] ^= s[3]; s[2] ^= t; s[3] = rotl(s[3], 45); return a; }
  double uni() { return (next() >> 11) * 0x1.0p-53; } int below(int n) { return (int)(((__uint128_t)next() * (uint64_t)n) >> 64); } };
static inline int Q(int s) { return (s & 1) + (s >> 1) - 1; }
static inline int Sz(int s) { return (s & 1) - (s >> 1); }
static inline int Pd(int s) { return s == 0 || s == 3; }
static const int SW[5] = {0, 2, 1, 3, 4}, PW[5] = {1, 4, 20, 100, 500}, OFF[5] = {0, 1, -1, 8, -8};
static inline int st(int x, int t) { return t ? SW[x] : x; }
struct Par { int ntc, nbc, resp, ng; double U, c0; const int *nn, *slot, *tc, *bc, *perm; const double *chi, *Phi, *V, *b0, *kap, *f0, *fm, *ja, *hop, *prof, *w, *u, *v, *bs, *gs, *cf; const Par* next; };
template <class R> struct Al { typedef R value_type; Al() {} template <class U> Al(const Al<U>&) {} R* allocate(size_t n) { return (R*)aligned_alloc(64, (n * sizeof(R) + 63) & ~(size_t)63); } void deallocate(R* p, size_t) { free(p); } template <class U> bool operator==(const Al<U>&) const { return true; } template <class U> bool operator!=(const Al<U>&) const { return false; } };
template <class R> using AV = std::vector<R, Al<R>>;
template <class R> struct Model { Par p; std::unique_ptr<Model<R>> nx; int tg[C][6]; int nb[L][5]; AV<R> ef, fm, cf; std::vector<int> bl[L]; R b0[L][L], kap[5][2][4], hop[8][4][4][5], prof[L]; int P1[36], P2[36], P3[36], P4[36];
  Model(const Par* q) { p = *q; if (p.next) nx.reset(new Model<R>(p.next)); for (int c = 0; c < C; c++) { int i = c % L, o = c - i; tg[c][0] = c; tg[c][1] = L - o + i; for (int d = 0; d < 4; d++) tg[c][2 + d] = p.nn[4 * i + d] < 0 ? c : o + p.nn[4 * i + d]; }
    ef.resize(p.ntc * NT); fm.resize(p.ntc * NT); for (int k = 0; k < p.ntc * NT; k++) { ef[k] = (R)exp(p.f0[k]); fm[k] = (R)p.fm[k]; } cf.resize((size_t)p.nbc * 16 * 64, 0); for (int b = 0; b < p.nbc * 16; b++) for (int k = 0; k < NM; k++) cf[(size_t)b * 64 + k] = (R)p.cf[(size_t)b * NM + k];
    for (int i = 0; i < L; i++) { prof[i] = (R)p.prof[i]; for (int j = 0; j < L; j++) { b0[i][j] = (R)p.b0[i * L + j]; if (p.b0[i * L + j] != 0 || p.slot[i * L + j] >= 0) bl[i].push_back(j); } }
    for (int k = 0; k < 40; k++) kap[k / 8][k / 4 % 2][k % 4] = (R)p.kap[k]; for (int k = 0; k < 80 * p.ntc; k++) hop[k / 80][k / 20 % 4][k / 5 % 4][k % 5] = (R)p.hop[k];
    int z = 0; for (int a = 0; a < 4; a++) for (int b = a + 1; b < 4; b++) for (int c = 0; c < 4; c++) for (int d = c + 1; d < 4; d++) { P1[z] = a * 4 + c; P2[z] = b * 4 + d; P3[z] = a * 4 + d; P4[z] = b * 4 + c; z++; } }
  R bel(int i, int j, int pr, int xj) const { int sl = p.slot[i * L + j]; return b0[i][j] + (sl >= 0 ? kap[sl][pr][xj] : (R)0); } };
template <class R> struct VT; template <> struct VT<float> { typedef float V __attribute__((vector_size(64), aligned(4))); }; template <> struct VT<double> { typedef double V __attribute__((vector_size(64), aligned(8))); };
template <class R> using VU = typename VT<R>::V;
// d[0..W) += f * sum_q co[q cs] rows[q rs + .]
template <class R, int W> static inline void comb(R* __restrict d, int n, const R* co, int cs, const R* rows, int rs, R f) { typedef VU<R> V; constexpr int z = 64 / sizeof(R), K = W / z; V a[K]; for (int k = 0; k < K; k++) a[k] = *(const V*)(d + k * z);
  for (int q = 0; q < n; q++) { const V c = (V){} + co[q * cs] * f; const R* r = rows + (size_t)q * rs; for (int k = 0; k < K; k++) a[k] += c * *(const V*)(r + k * z); } for (int k = 0; k < K; k++) *(V*)(d + k * z) = a[k]; }
template <class R, int W> static inline void axpy(R* __restrict d, R f, const R* r) { for (int k = 0; k < W; k++) d[k] += f * r[k]; }
template <class R> static inline R dotn(const R* a, const R* b) { typedef VU<R> V; constexpr int z = 64 / sizeof(R), K = NP / z; V s = {}; for (int k = 0; k < K; k++) s += *(const V*)(a + k * z) * *(const V*)(b + k * z); R o = 0; for (int k = 0; k < z; k++) o += s[k]; return o; }
static double TMX = 300, WHI = 15, WLO = .03;
struct Work { AV<double> B, E, Rd, M, Mi, T, Rg, bT, TR, wk; std::vector<I> pv; };
static Work& work() { static thread_local Work w; if (w.B.empty()) { for (auto* a : {&w.B, &w.E, &w.Rd, &w.M, &w.Mi, &w.T, &w.Rg, &w.bT, &w.TR}) a->assign((size_t)C * C, 0); w.wk.resize(64 * C); w.pv.resize(C); } return w; }
template <class R> struct Chain {
  const Model<R>* m; int gi = 0; const int* bc = nullptr; int8_t s[L + 1]; int at[N], idx[C], code[2][L];
  alignas(64) R E[C][8], T[C][NP], Tt[N][C], TE[C][NP], BT[C][NP], bTt[N][C], Qm[C][C], EQ[C][C], bTB[C][C], Gl[20][GS], Gn[20][GS], ce[2][NM][L];
  double fq[L], fs[L], fp[L], lj, ld, cs, csn, dj, det; int sg, since;
  int a, b, na, nb, nA, A[MX], ncode[MX], nR, Rk[4], Rn[4], n, nCc, Cc[4]; bool mv[4]; alignas(64) R nE[MX][8], dE[MX][8], rowB[4][L], Uc[MX][NP], PT[MX][NP], S[MX][MX], F[MX][C], A1[MX][AS], TU[MX][C]; int piv[MX];
  int star(int i, int t) const { int v = st(s[i], t); for (int d = 0; d < 4; d++) { int j = m->p.nn[4 * i + d]; v += PW[d + 1] * (j < 0 ? 4 : st(s[j], t)); } return v; }
  void erow(int c, int cd, R* e) const { const int i = c % L, x = cd & 3, k = m->p.tc[c] * NT + cd; const R D = m->ef[k]; e[0] = D; e[1] = D * m->prof[i] * m->fm[k]; for (int d = 0; d < 4; d++) e[2 + d] = D * m->hop[m->p.tc[c]][d][cd % 4][cd / PW[d + 1] % 5]; (void)x; e[6] = e[7] = 0; }
  void setc(int d, int i, int x, int y) { const int k = bc[d * L + i]; if (k < 0) return; const R* q = &m->cf[(size_t)(k * 16 + x * 4 + y) * 64]; for (int e = 0; e < NM; e++) ce[d][e][i] = q[e]; }
  void ptrs(R* G, int d, R** x) const { const int dd = d ? 3 : 1, rv = d ? 4 : 2, o = d ? 8 : 1; for (int c = 0; c < 2; c++) for (int e = 0; e < 2; e++) { x[c * 4 + e] = G + (2 * c + e) * GS + PAD; x[(2 + c) * 4 + e] = G + (4 * dd + 2 * c + e) * GS + PAD; x[(2 + c) * 4 + 2 + e] = G + (2 * c + e) * GS + PAD + o; x[c * 4 + 2 + e] = G + (4 * rv + 2 * c + e) * GS + PAD + o; } }
  double contract(const R* G) const { typedef VU<R> V; constexpr int z = 64 / sizeof(R); V sum = {}; for (int d = 0; d < 2; d++) { R* x[16]; ptrs((R*)G, d, x); for (int i = 0; i < L; i += z) { V v[16]; for (int k = 0; k < 16; k++) { v[k] = *(const V*)(x[k] + i); sum += v[k] * *(const V*)&ce[d][k][i]; } for (int k = 0; k < 36; k++) sum += *(const V*)&ce[d][16 + k][i] * (v[m->P1[k]] * v[m->P2[k]] - v[m->P3[k]] * v[m->P4[k]]); } } double o = 0; for (int k = 0; k < z; k++) o += sum[k]; return o; }
  void order() { int k = 0; for (int c = 0; c < C; c++) if (s[c % L] >> (c / L) & 1) at[k++] = c; }
  void caches() { const Model<R>& M = *m; memset(TE, 0, sizeof TE); for (int c = 0; c < C; c++) for (int e = 0; e < 6; e++) if (E[c][e] != 0) axpy<R, NP>(TE[c], E[c][e], T[M.tg[c][e]]);
    if (!M.p.resp) return; memset(EQ, 0, sizeof EQ); for (int c = 0; c < C; c++) for (int e = 0; e < 6; e++) if (E[c][e] != 0) axpy<R, C>(EQ[c], E[c][e], Qm[M.tg[c][e]]);
    memset(bTB, 0, sizeof bTB); for (int c = 0; c < C; c++) { alignas(64) R co[N], rw[1]; (void)rw; int k0 = 0; for (int k = 0; k < N; k++) co[k] = BT[c][k]; (void)k0; const R* rows[N]; R cc[N]; int q = 0; for (int k = 0; k < N; k++) if (co[k] != 0) { rows[q] = bTt[k]; cc[q++] = co[k]; }
      typedef VU<R> V; constexpr int z = 64 / sizeof(R), K = C / z; V v[K] = {}; for (int k = 0; k < q; k++) { const V f = (V){} + cc[k]; for (int y = 0; y < K; y++) v[y] += f * *(const V*)(rows[k] + y * z); } for (int y = 0; y < K; y++) *(V*)(bTB[c] + y * z) = v[y]; } }
  bool light = false, dirty = false;                                         // light: only log psi, no tables for moves
  bool refresh() { const Model<R>& M = *m; const Par& p = M.p; Work& w = work(); since = 0; dirty = false; s[L] = 4; std::fill(idx, idx + C, -1); for (int k = 0; k < N; k++) idx[at[k]] = k;
    lj = 0; for (int t = 0; t < 2; t++) for (int i = 0; i < L; i++) { int cd = star(i, t), c = t * L + i, k = p.tc[c] * NT + cd; code[t][i] = cd; double D = exp(p.f0[k]); double* e = &w.E[(size_t)c * 8]; e[0] = D; e[1] = D * p.prof[i] * p.fm[k]; for (int d = 0; d < 4; d++) e[2 + d] = D * p.hop[p.tc[c] * 80 + (d * 4 + cd % 4) * 5 + cd / PW[d + 1] % 5]; for (int q = 0; q < 6; q++) E[c][q] = (R)e[q]; E[c][6] = E[c][7] = 0; if (!t) lj += p.ja[k]; }
    std::fill(w.B.begin(), w.B.begin() + N * C, 0.0); std::fill(w.Rd.begin(), w.Rd.begin() + N * C, 0.0); memset(BT, 0, sizeof BT);
    for (int k = 0; k < N; k++) { int c = at[k], t = c / L, i = c % L, pr = s[i] == 3; for (int j : M.bl[i]) { int sl = p.slot[i * L + j]; double x = p.b0[i * L + j] + (sl >= 0 ? p.kap[(sl * 2 + pr) * 4 + st(s[j], t)] : 0.0); w.B[k * C + t * L + j] = x; BT[t * L + j][k] = (R)x; const double* e = &w.E[(size_t)(t * L + j) * 8]; for (int q = 0; q < 6; q++) w.Rd[k * C + M.tg[t * L + j][q]] += x * e[q]; } }
    gemm(0, 0, N, N, C, 1.0, w.Rd.data(), C, p.Phi + (size_t)gi * C * N, N, 0.0, w.Mi.data(), N); I n_ = N, info, lw = w.wk.size(); scipy_dgetrf_64_(&n_, &n_, w.Mi.data(), &n_, w.pv.data(), &info); if (info) return false;
    ld = 0; sg = 1; for (int i = 0; i < N; i++) { double d = w.Mi[i * N + i]; ld += log(fabs(d)); if ((d < 0) != (w.pv[i] != i + 1)) sg = -sg; } scipy_dgetri_64_(&n_, w.Mi.data(), &n_, w.pv.data(), w.wk.data(), &lw, &info); if (info) return false;
    gemm(0, 0, C, N, N, 1.0, p.Phi + (size_t)gi * C * N, N, w.Mi.data(), N, 0.0, w.T.data(), N); memset(T, 0, sizeof T); for (int c = 0; c < C; c++) for (int k = 0; k < N; k++) T[c][k] = Tt[k][c] = (R)w.T[c * N + k];
    cs = 0; if (p.resp) { for (int t = 0; t < 2; t++) { gemm(0, 0, N, L, L, 1.0, &w.Rd[t * L], C, p.gs + t * L * L, L, 0.0, &w.Rg[t * L], C); gemm(0, 0, L, N, L, 1.0, p.bs + t * L * L, L, &w.T[t * L * N], N, 0.0, &w.bT[t * L * N], N); }
      gemm(0, 0, C, C, N, -1.0, w.T.data(), N, w.Rg.data(), C, 0.0, w.TR.data(), C); for (int t = 0; t < 2; t++) for (int i = 0; i < L; i++) for (int j = 0; j < L; j++) w.TR[(t * L + i) * C + t * L + j] += p.gs[(t * L + i) * L + j]; for (int q = 0; q < C; q++) for (int e = 0; e < C; e++) Qm[q][e] = (R)w.TR[q * C + e];
      for (int c = 0; c < C; c++) for (int k = 0; k < N; k++) bTt[k][c] = (R)w.bT[c * N + k]; memset(Gl, 0, sizeof Gl); memset(Gn, 0, sizeof Gn); memset(ce, 0, sizeof ce);
      for (int d = 0; d < 5; d++) for (int i = 0; i < L; i++) { int j = d ? p.nn[4 * i + d - 1] : i; if (j < 0) continue; for (int c = 0; c < 2; c++) for (int e = 0; e < 2; e++) { double v = 0; for (int k = 0; k < N; k++) v += w.bT[(c * L + j) * N + k] * w.Rg[k * C + e * L + i]; Gl[4 * d + 2 * c + e][PAD + i] = (R)v; } }
      for (int d = 0; d < 2; d++) for (int i = 0; i < L; i++) if (bc[d * L + i] >= 0) setc(d, i, s[i], s[i + (d ? 8 : 1)]); cs = contract(Gl[0]); }
    if (!light) caches(); for (int i = 0; i < L; i++) { double x = 0, y = 0, z = 0; for (int j = 0; j < L; j++) { x += p.w[i * L + j] * Q(s[j]); y += p.u[i * L + j] * Sz(s[j]); z += p.v[i * L + j] * Pd(s[j]); } fq[i] = x; fs[i] = y; fp[i] = z; lj += .5 * (x * Q(s[i]) + y * Sz(s[i]) + z * Pd(s[i])); }
    return true; }
  // sum over exchanges of a single up i with a single down j of psi0(x')/psi0(x), from the flips of single sites: lev 0: only the flipped electron's row, 1: also the inner layer of the flipped site, 2: also of its neighbours
  // (then exact for sites more than two steps apart; closer pairs add the two changes). Uses the double matrices of the last refresh() on this thread.
  int slev = -1; double ssum = 0; float* sdbg = nullptr;
  double spinsum(int lev) { const Model<R>& M = *m; const Par& p = M.p; Work& w = work(); constexpr int KM = 14; struct Site { int i, e, t, k, kr, col[KM]; double lj, dt; double P[KM][N], Uu[KM][N], inv[KM * KM], db[C]; }; static thread_local std::vector<Site> S_; S_.resize(L); int ns = 0;
    auto de = [&](int c, int cd, double* e) { const int i = c % L, k = p.tc[c] * NT + cd; const double D = exp(p.f0[k]); e[0] = D; e[1] = D * p.prof[i] * p.fm[k]; for (int d = 0; d < 4; d++) e[2 + d] = D * p.hop[p.tc[c] * 80 + (d * 4 + cd % 4) * 5 + cd / PW[d + 1] % 5]; };
    auto addT = [&](double* o, int c, const double* e) { for (int q = 0; q < 6; q++) if (e[q] != 0) { const double* r = &w.T[(size_t)M.tg[c][q] * N]; for (int k = 0; k < N; k++) o[k] += e[q] * r[k]; } };
    for (int i = 0; i < L; i++) { const int o = s[i]; if (o != 1 && o != 2) continue; Site& z = S_[ns]; z.i = i; z.t = o == 2; const int t = z.t, u = 1 - t, sn = 3 - o; z.e = idx[t * L + i]; z.k = 0; z.lj = 0; double en[10][8]; int ec[10], nec = 0; int kk[5], nk = 0; kk[nk++] = i; for (int d = 0; d < 4; d++) if (p.nn[4 * i + d] >= 0) kk[nk++] = p.nn[4 * i + d];
      s[i] = sn; double colk[2][N]; memset(colk, 0, sizeof colk); if (lev >= 1) for (int tt = 0; tt < 2; tt++) { const int y1 = st(sn, tt), y0 = st(o, tt); for (int d = 0; d < 4; d++) { int j = p.nn[4 * i + d]; if (j < 0) continue; int e = idx[tt * L + j]; if (e < 0) continue; const int sl = p.slot[j * L + i], pr = s[j] == 3; colk[tt][e] = p.kap[(sl * 2 + pr) * 4 + y1] - p.kap[(sl * 2 + pr) * 4 + y0]; } }
      for (int q = 0; q < nk; q++) for (int tt = 0; tt < 2; tt++) { const int c = tt * L + kk[q], cd = star(kk[q], tt); if (!tt) z.lj += p.ja[p.tc[kk[q]] * NT + cd] - p.ja[p.tc[kk[q]] * NT + code[0][kk[q]]]; de(c, cd, en[nec]); ec[nec++] = c; if (lev < (q ? 2 : 1)) continue; double dE[8]; for (int f = 0; f < 6; f++) dE[f] = en[nec - 1][f] - w.E[(size_t)c * 8 + f]; double* P = z.P[z.k]; memset(P, 0, sizeof z.P[0]); addT(P, c, dE); for (int e = 0; e < N; e++) z.Uu[z.k][e] = w.B[(size_t)e * C + c] + (q ? 0.0 : colk[tt][e]); z.col[z.k++] = c; }
      if (lev >= 1) for (int tt = 0; tt < 2; tt++) { bool any = false; for (int e = 0; e < N; e++) any |= colk[tt][e] != 0; if (!any) continue; double* P = z.P[z.k]; memset(P, 0, sizeof z.P[0]); addT(P, tt * L + i, &w.E[(size_t)(tt * L + i) * 8]); memcpy(z.Uu[z.k], colk[tt], sizeof colk[0]); z.col[z.k++] = -1; }
      // the electron's own row: exact new row minus its old row after the changes above
      memset(z.db, 0, sizeof z.db); double* P = z.P[z.k]; memset(P, 0, sizeof z.P[0]); auto row = [&](int c, double b, bool full) { const double* e = &w.E[(size_t)c * 8]; for (int q = 0; q < nec; q++) if (ec[q] == c && (full || lev >= (q < 2 ? 1 : 2))) e = en[q]; double x[8]; for (int f = 0; f < 6; f++) x[f] = b * e[f]; addT(P, c, x); z.db[c] += b; };
      for (int j : M.bl[i]) { const int sl = p.slot[i * L + j]; row(u * L + j, p.b0[i * L + j] + (sl >= 0 ? p.kap[sl * 8 + st(s[j], u)] : 0.0), true); row(t * L + j, -w.B[(size_t)z.e * C + t * L + j], false); } memset(z.Uu[z.k], 0, sizeof z.Uu[0]); z.Uu[z.k][z.e] = 1; z.kr = z.k; z.col[z.k++] = -1; s[i] = o;
      double A_[KM * KM]; const int K = z.k; for (int a = 0; a < K; a++) for (int b = 0; b < K; b++) { double v = a == b; for (int e = 0; e < N; e++) v += z.P[a][e] * z.Uu[b][e]; A_[a * K + b] = v; }
      // inverse and determinant by Gauss-Jordan with row pivots
      double* V = z.inv; for (int a = 0; a < K * K; a++) V[a] = 0; for (int a = 0; a < K; a++) V[a * K + a] = 1; z.dt = 1; for (int q = 0; q < K; q++) { int b = q; for (int a = q + 1; a < K; a++) if (fabs(A_[a * K + q]) > fabs(A_[b * K + q])) b = a; if (b != q) { z.dt = -z.dt; for (int f = 0; f < K; f++) { std::swap(A_[q * K + f], A_[b * K + f]); std::swap(V[q * K + f], V[b * K + f]); } } const double d = A_[q * K + q]; z.dt *= d; const double g = 1 / d; for (int f = 0; f < K; f++) { A_[q * K + f] *= g; V[q * K + f] *= g; } for (int a = 0; a < K; a++) if (a != q) { const double g = A_[a * K + q]; if (g == 0) continue; for (int f = 0; f < K; f++) { A_[a * K + f] -= g * A_[q * K + f]; V[a * K + f] -= g * V[q * K + f]; } } }
      ns++; }
    double sum = 0; for (int x = 0; x < ns; x++) if (!S_[x].t) for (int y = 0; y < ns; y++) if (S_[y].t) { const Site &a = S_[x], &b = S_[y]; const int Ka = a.k, Kb = b.k; double Wab[KM * KM], Wba[KM * KM], X[KM * KM], Y[KM * KM], D[KM * KM];
        for (int q = 0; q < Ka; q++) for (int f = 0; f < Kb; f++) { double v = 0; for (int e = 0; e < N; e++) v += a.P[q][e] * b.Uu[f][e]; Wab[q * Kb + f] = v; } for (int f = 0; f < Kb; f++) if (b.col[f] >= 0) Wab[a.kr * Kb + f] -= a.db[b.col[f]];
        for (int q = 0; q < Kb; q++) for (int f = 0; f < Ka; f++) { double v = 0; for (int e = 0; e < N; e++) v += b.P[q][e] * a.Uu[f][e]; Wba[q * Ka + f] = v; } for (int f = 0; f < Ka; f++) if (a.col[f] >= 0) Wba[b.kr * Ka + f] -= b.db[a.col[f]];
        auto mul = [](const double* A, const double* B, double* O, int n1, int n2, int n3) { for (int i = 0; i < n1; i++) { double* o = O + i * n3; for (int j = 0; j < n3; j++) o[j] = 0; for (int k = 0; k < n2; k++) { const double f = A[i * n2 + k]; const double* r = B + k * n3; for (int j = 0; j < n3; j++) o[j] += f * r[j]; } } };
        mul(a.inv, Wab, X, Ka, Ka, Kb); mul(b.inv, Wba, Y, Kb, Kb, Ka); mul(X, Y, D, Ka, Kb, Ka); for (int q = 0; q < Ka * Ka; q++) D[q] = -D[q]; for (int q = 0; q < Ka; q++) D[q * Ka + q] += 1; double dt = a.dt * b.dt; for (int q = 0; q < Ka; q++) { int g = q; for (int f = q + 1; f < Ka; f++) if (fabs(D[f * Ka + q]) > fabs(D[g * Ka + q])) g = f; if (g != q) { dt = -dt; for (int f = q; f < Ka; f++) std::swap(D[q * Ka + f], D[g * Ka + f]); } const double d = D[q * Ka + q]; dt *= d; if (d == 0) break; for (int f = q + 1; f < Ka; f++) { const double h = D[f * Ka + q] / d; for (int l = q + 1; l < Ka; l++) D[f * Ka + l] -= h * D[q * Ka + l]; } }
        const int i = a.i, j = b.i; double dj = -2 * fs[i] + 2 * fs[j] + 2 * (p.u[i * L + i] + p.u[j * L + j]) - 4 * p.u[i * L + j]; const int xx = abs(i / 8 - j / 8) + abs(i % 8 - j % 8); if (xx > 2) dj += a.lj + b.lj; else { s[i] = 2; s[j] = 1; int q[10], nq = 0; auto ad = [&](int v) { if (v < 0) return; for (int f = 0; f < nq; f++) if (q[f] == v) return; q[nq++] = v; }; ad(i); ad(j); for (int d = 0; d < 4; d++) { ad(p.nn[4 * i + d]); ad(p.nn[4 * j + d]); } for (int f = 0; f < nq; f++) dj += p.ja[p.tc[q[f]] * NT + star(q[f], 0)] - p.ja[p.tc[q[f]] * NT + code[0][q[f]]]; s[i] = 1; s[j] = 2; }
        dt *= exp(dj); if (sdbg) sdbg[i * L + j] = (float)dt; sum += dt; }
    return sum; }
  double tmax() const { R v = 0; for (int c = 0; c < C; c++) for (int k = 0; k < NP; k++) { R x = std::fabs(T[c][k]); v = x > v ? x : v; } return v; }
  double amp() const { return m->p.c0 + cs; }
  double lpsi() const { return ld + lj + log(fabs(amp())); }
  int sign() const { return amp() < 0 ? -sg : sg; }
  // psi0'/psi0 for sites a, b taking the states na, nb
  double prepare(int a_, int b_, int na_, int nb_) { const Model<R>& M = *m; const Par& p = M.p; a = a_; b = b_; na = na_; nb = nb_; const int oa = s[a], ob = s[b];
    auto quad = [&](const double* w, const double* f, int xa, int xb) { return xa * f[a] + xb * f[b] + .5 * (xa * xa * w[a * L + a] + xb * xb * w[b * L + b]) + xa * xb * w[a * L + b]; };
    dj = quad(p.w, fq, Q(na) - Q(oa), Q(nb) - Q(ob)) + quad(p.u, fs, Sz(na) - Sz(oa), Sz(nb) - Sz(ob)) + quad(p.v, fp, Pd(na) - Pd(oa), Pd(nb) - Pd(ob));
    int sites[10], ns = 0; auto add = [&](int i) { if (i < 0) return; for (int q = 0; q < ns; q++) if (sites[q] == i) return; sites[ns++] = i; }; add(a); add(b); for (int d = 0; d < 4; d++) { add(p.nn[4 * a + d]); add(p.nn[4 * b + d]); }
    s[a] = na; s[b] = nb; nA = 0; for (int q = 0; q < ns; q++) for (int t = 0; t < 2; t++) { int i = sites[q], c = t * L + i, cd = star(i, t); if (cd == code[t][i]) continue; if (!t) dj += p.ja[p.tc[i] * NT + cd] - p.ja[p.tc[i] * NT + code[0][i]]; erow(c, cd, nE[nA]); for (int e = 0; e < 8; e++) dE[nA][e] = nE[nA][e] - E[c][e]; A[nA] = c; ncode[nA++] = cd; }
    nR = 0; for (int t = 0; t < 2; t++) { bool a0 = oa >> t & 1, a1 = na >> t & 1, b0 = ob >> t & 1; if (a0 != a1) { Rk[nR] = idx[t * L + (a0 ? a : b)]; Rn[nR] = t * L + (a0 ? b : a); mv[nR++] = true; } else { if (a0) { Rk[nR] = idx[t * L + a]; Rn[nR] = t * L + a; mv[nR++] = false; } if (b0) { Rk[nR] = idx[t * L + b]; Rn[nR] = t * L + b; mv[nR++] = false; } } }
    for (int q = 0; q < nR; q++) { int t = Rn[q] / L, i = Rn[q] % L, pr = s[i] == 3; memcpy(rowB[q], M.b0[i], sizeof(R) * L); for (int d = 0; d < 5; d++) { int j = d ? p.nn[4 * i + d - 1] : i; if (j >= 0) rowB[q][j] += M.kap[d][pr][st(s[j], t)]; } }
    n = 0; for (int y = 0; y < nA; y++, n++) { const int c = A[y], t = c / L, j = c % L; memcpy(Uc[n], BT[c], sizeof(R) * NP); if (j == a || j == b) { const int x = st(s[j], t); for (int d = 0; d < 4; d++) { int i = p.nn[4 * j + d]; if (i < 0 || i == a || i == b) continue; int k = idx[t * L + i]; if (k >= 0) Uc[n][k] = M.bel(i, j, s[i] == 3, x); } } for (int q = 0; q < nR; q++) Uc[n][Rk[q]] = Rn[q] / L == t ? rowB[q][j] : (R)0;
      R* o = PT[n]; const R* e = dE[y]; const int* g = M.tg[c]; const R *t0 = T[g[0]], *t1 = T[g[1]], *t2 = T[g[2]], *t3 = T[g[3]], *t4 = T[g[4]], *t5 = T[g[5]]; for (int k = 0; k < NP; k++) o[k] = e[0] * t0[k] + e[1] * t1[k] + e[2] * t2[k] + e[3] * t3[k] + e[4] * t4[k] + e[5] * t5[k]; }
    nCc = 0; for (int t = 0; t < 2; t++) for (int h = 0; h < 2; h++) { const int j = h ? b : a, x = st(s[j], t), y = st(h ? ob : oa, t); if (x == y) continue; bool any = false; memset(Uc[n], 0, sizeof(R) * NP); for (int d = 0; d < 4; d++) { int i = p.nn[4 * j + d]; if (i < 0 || i == a || i == b) continue; int k = idx[t * L + i]; if (k < 0) continue; int sl = p.slot[i * L + j], pr = s[i] == 3; R v = M.kap[sl][pr][x] - M.kap[sl][pr][y]; if (v != 0) { Uc[n][k] = v; any = true; } } if (!any) continue; Cc[nCc++] = t * L + j; memcpy(PT[n], TE[t * L + j], sizeof(R) * NP); n++; }
    for (int q = 0; q < nR; q++, n++) { memset(Uc[n], 0, sizeof(R) * NP); Uc[n][Rk[q]] = 1; const int t = Rn[q] / L, i = Rn[q] % L; memset(PT[n], 0, sizeof(R) * NP); for (int j : M.bl[i]) axpy<R, NP>(PT[n], rowB[q][j], TE[t * L + j]); PT[n][Rk[q]] -= 1; }
    s[a] = oa; s[b] = ob; const int n0 = nA + nCc;
    for (int v = 0; v < n; v++) { for (int z = 0; z < n0; z++) S[v][z] = dotn(PT[v], Uc[z]); for (int q = 0; q < nR; q++) S[v][n0 + q] = PT[v][Rk[q]]; S[v][v] += 1; }
    det = 1; for (int k = 0; k < n; k++) { int q = k; for (int i = k + 1; i < n; i++) if (std::fabs(S[i][k]) > std::fabs(S[q][k])) q = i; piv[k] = q; if (q != k) { det = -det; for (int j = 0; j < MX; j++) std::swap(S[k][j], S[q][j]); } R d = S[k][k]; det *= d; if (d == 0) return 0; d = 1 / d; for (int i = k + 1; i < n; i++) { R f = S[i][k] *= d; for (int j = k + 1; j < n; j++) S[i][j] -= f * S[k][j]; } }
    return det * exp(dj); }
  template <int W> void solve(R* Y) { for (int k = 0; k < n; k++) if (piv[k] != k) std::swap_ranges(Y + (size_t)k * W, Y + (size_t)(k + 1) * W, Y + (size_t)piv[k] * W); for (int i = 1; i < n; i++) comb<R, W>(Y + (size_t)i * W, i, S[i], 1, Y, W, (R)-1);
    for (int i = n - 1; i >= 0; i--) { if (i + 1 < n) comb<R, W>(Y + (size_t)i * W, n - 1 - i, S[i] + i + 1, 1, Y + (size_t)(i + 1) * W, W, (R)-1); const R d = 1 / S[i][i]; R* y = Y + (size_t)i * W; for (int k = 0; k < W; k++) y[k] *= d; } }
  // (c0 + c.f') / (c0 + c.f); needs prepare() just before
  double factor() { if (!m->p.resp) return 1; const Model<R>& M = *m; const Par& p = M.p; int z = 0;
    for (int y = 0; y < nA; y++, z++) { const int* g = M.tg[A[y]]; const R* e = dE[y]; R* o = F[z]; const R *t0 = Qm[g[0]], *t1 = Qm[g[1]], *t2 = Qm[g[2]], *t3 = Qm[g[3]], *t4 = Qm[g[4]], *t5 = Qm[g[5]]; for (int k = 0; k < C; k++) o[k] = e[0] * t0[k] + e[1] * t1[k] + e[2] * t2[k] + e[3] * t3[k] + e[4] * t4[k] + e[5] * t5[k];
      R* u = A1[z] + PAD; const int c = A[y], t = c / L, j = c % L; memcpy(u, bTB[c], sizeof(R) * C); auto patch = [&](int k) { R v = Uc[z][k] - BT[c][k]; if (v != 0) axpy<R, C>(u, v, bTt[k]); }; if (j == a || j == b) for (int d = 0; d < 4; d++) { int i = p.nn[4 * j + d]; if (i < 0 || i == a || i == b) continue; int k = idx[t * L + i]; if (k >= 0) patch(k); } for (int q = 0; q < nR; q++) patch(Rk[q]); }
    for (int y = 0; y < nCc; y++, z++) { memcpy(F[z], EQ[Cc[y]], sizeof(R) * C); R* u = A1[z] + PAD; memset(u, 0, sizeof(R) * C); const int j = Cc[y] % L, t = Cc[y] / L; for (int d = 0; d < 4; d++) { int i = p.nn[4 * j + d]; if (i < 0 || i == a || i == b) continue; int k = idx[t * L + i]; if (k >= 0 && Uc[z][k] != 0) axpy<R, C>(u, Uc[z][k], bTt[k]); } }
    for (int q = 0; q < nR; q++, z++) { const int t = Rn[q] / L, i = Rn[q] % L; memset(F[z], 0, sizeof(R) * C); for (int j : M.bl[i]) axpy<R, C>(F[z], rowB[q][j], EQ[t * L + j]); memcpy(A1[z] + PAD, bTt[Rk[q]], sizeof(R) * C); }
    solve<C>(F[0]); typedef VU<R> V; constexpr int zz = 64 / sizeof(R);
    for (int d = 0; d < 5; d++) for (int c = 0; c < 2; c++) for (int i = 0; i < L; i += zz) { V v0 = *(const V*)&Gl[4 * d + 2 * c][PAD + i], v1 = *(const V*)&Gl[4 * d + 2 * c + 1][PAD + i]; const R *x = A1[0] + PAD + c * L + OFF[d] + i, *f0 = F[0] + i, *f1 = f0 + L; for (int q = 0; q < n; q++) { const V u = *(const V*)(x + (size_t)q * AS); v0 += u * *(const V*)(f0 + (size_t)q * C); v1 += u * *(const V*)(f1 + (size_t)q * C); } *(V*)&Gn[4 * d + 2 * c][PAD + i] = v0; *(V*)&Gn[4 * d + 2 * c + 1][PAD + i] = v1; }
    local(na, nb); csn = contract(Gn[0]); local(s[a], s[b]); return (p.c0 + csn) / (p.c0 + cs); }
  void local(int xa, int xb) { auto x = [&](int i) { return i == a ? xa : i == b ? xb : (int)s[i]; }; for (int h = 0; h < 2; h++) { int i = h ? b : a, j; if ((j = m->p.nn[4 * i]) >= 0) setc(0, i, x(i), x(j)); if ((j = m->p.nn[4 * i + 1]) >= 0) setc(0, j, x(j), x(i)); if ((j = m->p.nn[4 * i + 2]) >= 0) setc(1, i, x(i), x(j)); if ((j = m->p.nn[4 * i + 3]) >= 0) setc(1, j, x(j), x(i)); } }
  void accept() { const Model<R>& M = *m; const Par& p = M.p; solve<NP>(PT[0]); memset(TU, 0, sizeof(R) * n * C); for (int z = 0; z < n; z++) for (int k = 0; k < N; k++) if (Uc[z][k] != 0) axpy<R, C>(TU[z], Uc[z][k], Tt[k]);
    for (int c = 0; c < C; c++) { comb<R, NP>(T[c], n, &TU[0][c], C, PT[0], NP, (R)-1); for (int k = 0; k < N; k++) Tt[k][c] = T[c][k]; } if (p.resp) { for (int c = 0; c < C; c++) comb<R, C>(Qm[c], n, &TU[0][c], C, F[0], C, (R)-1); for (int k = 0; k < N; k++) comb<R, C>(bTt[k], n, &PT[0][k], NP, A1[0] + PAD, AS, (R)-1); memcpy(Gl, Gn, sizeof Gl); cs = csn; local(na, nb); }
    ld += log(fabs(det)); if (det < 0) sg = -sg; lj += dj; for (int y = 0; y < nA; y++) { memcpy(E[A[y]], nE[y], sizeof(R) * 8); code[A[y] / L][A[y] % L] = ncode[y]; }
    for (int q = 0; q < nR; q++) if (mv[q]) idx[at[Rk[q]]] = -1; for (int q = 0; q < nR; q++) if (mv[q]) { idx[Rn[q]] = Rk[q]; at[Rk[q]] = Rn[q]; }
    auto upd = [&](const double* w, double* f, int xa, int xb) { if (xa) for (int j = 0; j < L; j++) f[j] += xa * w[a * L + j]; if (xb) for (int j = 0; j < L; j++) f[j] += xb * w[b * L + j]; }; upd(p.w, fq, Q(na) - Q(s[a]), Q(nb) - Q(s[b])); upd(p.u, fs, Sz(na) - Sz(s[a]), Sz(nb) - Sz(s[b])); upd(p.v, fp, Pd(na) - Pd(s[a]), Pd(nb) - Pd(s[b])); s[a] = na; s[b] = nb;
    for (int q = 0; q < nR; q++) { int t = Rn[q] / L; for (int j = 0; j < L; j++) BT[t * L + j][Rk[q]] = rowB[q][j]; } for (int h = 0; h < 2; h++) { int j = h ? b : a; for (int t = 0; t < 2; t++) for (int d = 0; d < 4; d++) { int i = p.nn[4 * j + d]; if (i < 0) continue; int k = idx[t * L + i]; if (k >= 0) BT[t * L + j][k] = M.bel(i, j, s[i] == 3, st(s[j], t)); } }
    caches(); since++; }
};
// sum over lattice images; image 0 is the identity. perm[g][i]: where site i goes
template <class R> struct Multi { const Model<R>* m; int ng; std::vector<std::unique_ptr<Chain<R>>> c; double lref, w[8], tot, r_[8]; const int* pm[8]; double ch[8]; int set_[8]; Rng r; long acc = 0, prop = 0, nre = 0;
  void init(const Model<R>* m_) { m = m_; ng = 0; int k = 0; for (const Model<R>* q = m; q; q = q->nx.get(), k++) for (int g = 0; g < q->p.ng; g++, ng++) { c.emplace_back(new (std::align_val_t(64)) Chain<R>()); c[ng]->m = q; c[ng]->gi = g; c[ng]->bc = q->p.bc + g * 2 * L; pm[ng] = q->p.perm + g * L; ch[ng] = q->p.chi[g]; set_[ng] = k; } }
  bool set(const int8_t* x) { for (int g = 0; g < ng; g++) { Chain<R>& q = *c[g]; for (int i = 0; i < L; i++) q.s[pm[g][i]] = x[i]; q.s[L] = 4; if (!g) q.order(); else for (int k = 0; k < N; k++) q.at[k] = c[0]->at[k] / L * L + pm[g][c[0]->at[k] % L]; } return refresh(); }
  bool refresh() { for (int g = 0; g < ng; g++) if (!c[g]->refresh()) return false; weights(); return true; }
  void weights() { lref = c[0]->lpsi(); tot = 0; for (int g = 0; g < ng; g++) { w[g] = ch[g] * c[g]->sign() * exp(c[g]->lpsi() - lref); tot += w[g]; } }
  double tmax() const { double v = 0; for (auto& q : c) v = std::max(v, q->tmax()); return v; }
  double lpsi() const { return lref + log(fabs(tot)); }
  int sign() const { int inv = 0; const int* a = c[0]->at; for (int i = 0; i < N; i++) for (int j = i + 1; j < N; j++) inv += a[j] < a[i]; return (tot < 0) != (inv & 1) ? -1 : 1; }
  double ratio(int a, int b, int na, int nb) { double s = 0; for (int g = 0; g < ng; g++) { double x = c[g]->prepare(pm[g][a], pm[g][b], na, nb); if (x != 0) x *= c[g]->factor(); s += w[g] * x; } return s / tot; }
  // local energy of the images whose share of the sum is at least `skip` (weighed among themselves); the others only count in psi
  bool on[8]; double ton;
  void choose(double skip) { double big = 0; for (int g = 0; g < ng; g++) big = std::max(big, fabs(w[g])); ton = 0; for (int g = 0; g < ng; g++) { on[g] = fabs(w[g]) >= skip * fabs(tot) || fabs(w[g]) == big; if (on[g]) { ton += w[g]; if (c[g]->light) c[g]->caches(); } } }
  double tmaxon() const { double v = 0; for (int g = 0; g < ng; g++) if (on[g] && fabs(w[g]) > .01 * fabs(tot)) v = std::max(v, c[g]->tmax()); return v; }
  double elocon() { double e = 0; const int8_t* s = c[0]->s; for (int i = 0; i < L; i++) if (s[i] == 3) e += m->p.U; for (int g = 0; g < ng; g++) if (on[g]) { const int* pm = this->pm[g]; double v = 0; for (int i = 0; i < L; i++) for (int d = 0; d < 4; d++) { int j = m->p.nn[4 * i + d]; if (j < 0) continue; for (int bit = 1; bit <= 2; bit++) if ((s[i] & bit) && !(s[j] & bit)) { double x = c[g]->prepare(pm[i], pm[j], s[i] ^ bit, s[j] ^ bit); if (x != 0) x *= c[g]->factor(); v += x; } } e -= w[g] / ton * v; } return e; }
  void accept() { for (int g = 0; g < ng; g++) c[g]->accept(); weights(); }
  void sweep(double pswap, double pany) { const int8_t* s = c[0]->s; for (int q = 0; q < L; q++) { double z = r.uni(); int i = r.below(L), j, x, y; if (z < pswap + pany) { j = z < pswap ? m->p.nn[4 * i + r.below(4)] : (i + 1 + r.below(L - 1)) % L; if (j < 0) continue; x = s[j]; y = s[i]; if (x == y) continue; } else { j = m->p.nn[4 * i + r.below(4)]; if (j < 0) continue; int bit = 1 + r.below(2); if (!((s[i] ^ s[j]) & bit)) continue; x = s[i] ^ bit; y = s[j] ^ bit; } prop++; double v = ratio(i, j, x, y); if (r.uni() < v * v) { for (auto& z : c) if (fabs(z->det) > WHI || fabs(z->det) < WLO) z->dirty = true; accept(); acc++; for (auto& z : c) if (!z->dirty && z->tmax() > TMX) z->dirty = true; tidy(1e-3); } } }
  // recompute in double the images that passed near a zero, once they weigh more than this share of the sum
  void tidy(double least) { bool ch = false; for (int g = 0; g < ng; g++) if (c[g]->dirty && fabs(w[g]) >= least * fabs(tot)) { c[g]->refresh(); ch = true; nre++; } if (ch) weights(); }
  double tmaxw() const { double v = 0; for (int g = 0; g < ng; g++) if (fabs(w[g]) > .01 * fabs(tot)) v = std::max(v, c[g]->tmax()); return v; }
  // sums of psi(x')/psi(x) over the hops of each kind, by the other spin on both ends: t[1] single to empty, t[2] pair splits, t[3] pair forms, t[4] pair moves; t[0] = number of pairs
  template <class F> void hops(double* t, F f) { for (int k = 0; k < 5; k++) t[k] = 0; const int8_t* s = c[0]->s; for (int i = 0; i < L; i++) t[0] += s[i] == 3; for (int i = 0; i < L; i++) for (int d = 0; d < 4; d++) { int j = m->p.nn[4 * i + d]; if (j < 0) continue; for (int bit = 1; bit <= 2; bit++) if ((s[i] & bit) && !(s[j] & bit)) { const double x = ratio(i, j, s[i] ^ bit, s[j] ^ bit); t[1 + (s[i] == 3) + 2 * (s[j] != 0)] += x; f(i, j, s[i] ^ bit, s[j] ^ bit, x); } } }
  // also picks one hop with probability |ratio| / W; pw = W times the sign of its ratio
  double eloc(int8_t* pk = nullptr, float* pw = nullptr) { double e = 0, W = 0, sg = 1; int q[4] = {0, 0, 0, 0}; const int8_t* s = c[0]->s; for (int i = 0; i < L; i++) if (s[i] == 3) e += m->p.U; for (int i = 0; i < L; i++) for (int d = 0; d < 4; d++) { int j = m->p.nn[4 * i + d]; if (j < 0) continue; for (int bit = 1; bit <= 2; bit++) if ((s[i] & bit) && !(s[j] & bit)) { const double x = ratio(i, j, s[i] ^ bit, s[j] ^ bit); e -= x; if (pk) { W += fabs(x); if (r.uni() * W < fabs(x)) { q[0] = i; q[1] = j; q[2] = s[i] ^ bit; q[3] = s[j] ^ bit; sg = x < 0 ? -1 : 1; } } } } if (pk) { memcpy(pk, s, L); if (W > 0) { pk[q[0]] = q[2]; pk[q[1]] = q[3]; } *pw = (float)(W * sg); } return e; }
};
static int8_t* OC2 = nullptr; static float* OW2 = nullptr;
template <class R> static int run_(const Par* p, int nc, int8_t* conf, uint64_t* rng, int burn, int ns, int thin, double pswap, double pany, int every, int8_t* oc, double* oe, double* ol, double* info) {
  auto M = std::make_unique<Model<R>>(p); auto M2 = std::make_unique<Model<double>>(p); scipy_openblas_set_num_threads64_(1); int bad = 0; double worst = 0; long A = 0, Pr = 0, slow = 0, nre = 0;
  #pragma omp parallel reduction(+ : bad, A, Pr, slow, nre) reduction(max : worst)
  { Multi<R> c; c.init(M.get()); Multi<double> cd; cd.init(M2.get());
    #pragma omp for schedule(dynamic, 1)
    for (int z = 0; z < nc; z++) { memcpy(c.r.s, rng + 4 * z, 32); c.acc = c.prop = 0; if (!c.set(conf + (size_t)z * L)) { bad++; continue; }
      auto step = [&]() { c.sweep(pswap, pany); if (c.c[0]->since >= every) { double o = c.lpsi(); if (!c.refresh()) { bad++; return; } worst = std::max(worst, fabs(o - c.lpsi())); } };
      for (int q = 0; q < burn; q++) step(); for (int q = 0; q < ns; q++) { for (int y = 0; y < thin; y++) step(); size_t o = (size_t)q * nc + z; if (oc) memcpy(oc + o * L, c.c[0]->s, L); c.tidy(0); if (sizeof(R) == 4 && oe && c.tmaxw() > TMX / 2) { slow++; if (!cd.set(c.c[0]->s)) { bad++; oe[o] = NAN; continue; } int8_t* k2 = OC2 ? OC2 + o * L : nullptr; float* w2 = OW2 ? OW2 + o : nullptr; memcpy(cd.r.s, c.r.s, 32); cd.r.uni(); oe[o] = cd.eloc(k2, w2); ol[o] = cd.lpsi(); continue; } if (oe) oe[o] = c.eloc(OC2 ? OC2 + o * L : nullptr, OW2 ? OW2 + o : nullptr); if (ol) ol[o] = c.lpsi(); }
      nre += c.nre; c.nre = 0; memcpy(conf + (size_t)z * L, c.c[0]->s, L); memcpy(rng + 4 * z, c.r.s, 32); A += c.acc; Pr += c.prop; } }
  info[0] = Pr ? (double)A / Pr : 0; info[1] = worst; info[2] = bad; info[3] = (double)slow / std::max(1, nc * ns); info[4] = Pr ? (double)nre / std::max(A, 1L) : 0; return bad; }
// class maps of the parameters: -1 = fixed
struct Cls { int nP; const int *b0, *kap, *f0, *fm, *ja, *hop, *J, *cf, *Y; const double *scf, *sY; const int* chi; int c0; const Cls* next; };
// d log psi1 / d theta of one image, times f, added to o
static thread_local double* SITE = nullptr;
static void grad(Chain<double>& c, const Cls& k, double f, double* o) { const Model<double>& M = *c.m; const Par& p = M.p; Work& w = work(); static thread_local AV<double> Te, Ge, Q_, P1g, Y1, Y3, Y4, Z; if (Te.empty()) for (auto* a : {&Te, &Ge, &Q_, &P1g, &Y1, &Y3, &Y4, &Z}) a->assign((size_t)C * C, 0);
  const double iA = 1 / c.amp(); memcpy(Te.data(), w.T.data(), sizeof(double) * C * N); gemm(0, 0, N, C, N, 1.0, w.Mi.data(), N, w.Rd.data(), C, 0.0, Q_.data(), C);
  if (p.resp) { alignas(64) double Gam[20][GS]; memset(Gam, 0, sizeof Gam); 
    for (int d = 0; d < 2; d++) { double *x[16], *y[16]; c.ptrs(c.Gl[0], d, x); c.ptrs(Gam[0], d, y); for (int i = 0; i < L; i++) { int bc = c.bc[d * L + i]; if (bc < 0) continue; int j = i + (d ? 8 : 1), lc = (bc * 16 + c.s[i] * 4 + c.s[j]) * NM; const double* q = p.cf + lc; const int* kc = k.cf ? k.cf + lc : nullptr; const double* sc = k.scf + lc; double v[16], g[16]; for (int e = 0; e < 16; e++) { v[e] = x[e][i]; g[e] = q[e]; }
        for (int e = 0; e < 36; e++) { const double z = q[16 + e], a1 = v[M.P1[e]], a2 = v[M.P2[e]], a3 = v[M.P3[e]], a4 = v[M.P4[e]]; g[M.P1[e]] += z * a2; g[M.P2[e]] += z * a1; g[M.P3[e]] -= z * a4; g[M.P4[e]] -= z * a3; if (kc && kc[16 + e] >= 0) o[kc[16 + e]] += f * iA * sc[16 + e] * (a1 * a2 - a3 * a4); } if (kc) for (int e = 0; e < 16; e++) if (kc[e] >= 0) o[kc[e]] += f * iA * sc[e] * v[e]; for (int e = 0; e < 16; e++) y[e][i] += g[e]; } }
    if (k.c0 >= 0) o[k.c0] += f * iA; std::fill(Y1.begin(), Y1.begin() + C * N, 0.0); std::fill(Y3.begin(), Y3.begin() + N * C, 0.0); gemm(0, 0, N, C, N, 1.0, w.Mi.data(), N, w.Rg.data(), C, 0.0, P1g.data(), C);
    for (int d = 0; d < 5; d++) for (int i = 0; i < L; i++) { int j = d ? p.nn[4 * i + d - 1] : i; if (j < 0) continue; for (int e = 0; e < 2; e++) for (int h = 0; h < 2; h++) { double g = Gam[4 * d + 2 * e + h][PAD + i] * iA; if (g == 0) continue; double* y = &Y1[(h * L + i) * N]; const double* t = &w.bT[(e * L + j) * N]; for (int q = 0; q < N; q++) y[q] += g * t[q]; for (int q = 0; q < N; q++) Y3[q * C + e * L + j] += g * P1g[q * C + h * L + i]; } }
    gemm(0, 0, C, N, C, 1.0, w.TR.data(), C, Y1.data(), N, 1.0, Te.data(), N); for (int t = 0; t < 2; t++) gemm(0, 0, N, L, L, 1.0, &Y3[t * L], C, p.bs + t * L * L, L, 1.0, &Q_[t * L], C); gemm(0, 0, N, N, C, 1.0, Y3.data(), C, w.bT.data(), N, 0.0, Y4.data(), N); gemm(0, 0, N, C, N, -1.0, Y4.data(), N, w.Rd.data(), C, 1.0, Q_.data(), C); }
  if (k.Y) { gemm(0, 0, N, NV, C, 1.0, Q_.data(), C, p.V + (size_t)c.gi * C * NV, NV, 0.0, Z.data(), NV); for (int q = 0; q < N * NV; q++) if (k.Y[q] >= 0) o[k.Y[q]] += f * k.sY[q] * Z[q]; }
  for (int q = 0; q < N; q++) { int r = c.at[q], t = r / L, i = r % L, pr = c.s[i] == 3; for (int j : M.bl[i]) { int a = t * L + j; double x = 0; for (int e = 0; e < 6; e++) x += w.E[a * 8 + e] * Te[M.tg[a][e] * N + q]; int z = k.b0[i * L + j]; if (z >= 0) o[z] += f * x; int sl = p.slot[i * L + j]; if (sl >= 0 && (z = k.kap[(sl * 2 + pr) * 4 + st(c.s[j], t)]) >= 0) o[z] += f * x; } }
  gemm(1, 1, C, C, N, 1.0, w.B.data(), C, Te.data(), N, 0.0, Ge.data(), C);
  for (int a = 0; a < C; a++) { int i = a % L, cd = c.code[a / L][i], z = p.tc[a] * NT + cd; const double *E = &w.E[a * 8], *g = &Ge[(size_t)a * C]; double v = 0; for (int e = 0; e < 6; e++) v += E[e] * g[M.tg[a][e]]; if (k.f0[z] >= 0) o[k.f0[z]] += f * v; if (k.fm[z] >= 0) o[k.fm[z]] += f * E[0] * p.prof[i] * g[M.tg[a][1]]; for (int d = 0; d < 4; d++) { int h = k.hop[p.tc[a] * 80 + (d * 4 + cd % 4) * 5 + cd / PW[d + 1] % 5]; if (h >= 0) o[h] += f * E[0] * g[M.tg[a][2 + d]]; } if (a < L && k.ja[z] >= 0) o[k.ja[z]] += f; }
  if (SITE) for (int a = 0; a < C; a++) { const double *E = &w.E[a * 8], *g = &Ge[(size_t)a * C]; double v = 0; for (int e = 0; e < 6; e++) v += E[e] * g[M.tg[a][e]]; SITE[a * 6] += f * v; for (int e = 1; e < 6; e++) SITE[a * 6 + e] += f * E[0] * g[M.tg[a][e]]; }
  for (int a = 0; a < L; a++) { double x[3] = {(double)Q(c.s[a]), (double)Sz(c.s[a]), (double)Pd(c.s[a])}; for (int q = 0; q < 3; q++) if (x[q] != 0) { const int* cj = k.J + (q * L + a) * L; for (int e = 0; e < L; e++) if (cj[e] >= 0) o[cj[e]] += f * .5 * x[q] * (q == 0 ? Q(c.s[e]) : q == 1 ? Sz(c.s[e]) : Pd(c.s[e])); } } }
extern "C" {
void ehopout(int8_t* c2, float* w2) { OC2 = c2; OW2 = w2; }
int erun(int single, const Par* p, int nc, int8_t* conf, uint64_t* rng, int burn, int ns, int thin, double pswap, double pany, int every, int8_t* oc, double* oe, double* ol, double* info) { return single ? run_<float>(p, nc, conf, rng, burn, ns, thin, pswap, pany, every, oc, oe, ol, info) : run_<double>(p, nc, conf, rng, burn, ns, thin, pswap, pany, every, oc, oe, ol, info); }
int eeval(const Par* p, int n, const int8_t* conf, double* oe, double* ol, int* osg, const Cls* k, float* O) { auto M = std::make_unique<Model<double>>(p); scipy_openblas_set_num_threads64_(1); int bad = 0;
  #pragma omp parallel reduction(+ : bad)
  { Multi<double> c; c.init(M.get()); std::vector<double> g(k ? k->nP : 1);
    #pragma omp for schedule(dynamic, 4)
    for (int z = 0; z < n; z++) { if (!c.set(conf + (size_t)z * L)) { bad++; ol[z] = -INFINITY; if (osg) osg[z] = 0; if (oe) oe[z] = NAN; if (O) memset(O + (size_t)z * k->nP, 0, sizeof(float) * k->nP); continue; } ol[z] = c.lpsi(); if (osg) osg[z] = c.sign(); if (oe) oe[z] = c.eloc();
      if (O) { std::fill(g.begin(), g.end(), 0.0); for (int q = 0; q < c.ng; q++) { const Cls* kq = k; for (int z_ = 0; z_ < c.set_[q] && kq; z_++) kq = kq->next; if (!kq || !kq->f0) continue; if (c.ng > 1) c.c[q]->refresh(); grad(*c.c[q], *kq, c.w[q] / c.tot, g.data()); if (k->chi && k->chi[q] >= 0) g[k->chi[q]] += c.w[q] / c.tot / p->chi[q]; } for (int q = 0; q < k->nP; q++) O[(size_t)z * k->nP + q] = (float)g[q]; } } }
  return bad; }
// log psi and sign (canonical order: spin up by site, then spin down) of n configurations, sites 0 empty, 1 up, 2 down, 3 both; from scratch, double precision
int eamp(const Par* p, int64_t n, const int8_t* conf, double* ol, int* osg) { auto M = std::make_unique<Model<double>>(p); scipy_openblas_set_num_threads64_(1); int bad = 0;
  #pragma omp parallel reduction(+ : bad)
  { Multi<double> c; c.init(M.get()); for (auto& q : c.c) q->light = true;
    #pragma omp for schedule(dynamic, 8)
    for (int64_t z = 0; z < n; z++) { if (!c.set(conf + (size_t)z * L)) { bad++; ol[z] = -1e300; osg[z] = 1; continue; } ol[z] = c.lpsi(); osg[z] = c.sign(); } }
  return bad; }
// e[n][k] = sum_x' H(x, x') psi0(x') A(x')^k / psi0(x), A = c0 + response, k = 0..K-1 (one image); A0[n] = A(x)
int epow(const Par* p, int n, const int8_t* conf, int K, double* A0, double* e) { auto M = std::make_unique<Model<double>>(p); scipy_openblas_set_num_threads64_(1); int bad = 0;
  #pragma omp parallel reduction(+ : bad)
  { Multi<double> c; c.init(M.get());
    #pragma omp for schedule(dynamic, 4)
    for (int z = 0; z < n; z++) { double* o = e + (size_t)z * K; if (!c.set(conf + (size_t)z * L)) { bad++; A0[z] = NAN; continue; } Chain<double>& q = *c.c[0]; const double A = A0[z] = q.amp(); double d = 0; for (int i = 0; i < L; i++) d += (q.s[i] == 3) * p->U; double w = 1; for (int k = 0; k < K; k++, w *= A) o[k] = d * w;
      for (int i = 0; i < L; i++) for (int h = 0; h < 4; h++) { int j = p->nn[4 * i + h]; if (j < 0) continue; for (int bit = 1; bit <= 2; bit++) if ((q.s[i] & bit) && !(q.s[j] & bit)) { double x = q.prepare(i, j, q.s[i] ^ bit, q.s[j] ^ bit); if (x == 0) continue; const double B = A * q.factor(); for (int k = 0; k < K; k++, x *= B) o[k] -= x; } } } }
  return bad; }
// one step with H by kinds of hops: T[n][5] as in hops(), HT[n][6]: (H phi_k)(x) / psi(x) for phi_0 = psi, phi_k = T_k psi
int ehops(const Par* p, int n, const int8_t* conf, double* T, double* HT, double* ol) { auto M = std::make_unique<Model<double>>(p); scipy_openblas_set_num_threads64_(1); int bad = 0;
  #pragma omp parallel reduction(+ : bad)
  { Multi<double> c, c2; c.init(M.get()); c2.init(M.get());
    #pragma omp for schedule(dynamic, 1)
    for (int z = 0; z < n; z++) { double *t = T + (size_t)z * 5, *h = HT + (size_t)z * 6; for (int k = 0; k < 6; k++) h[k] = NAN; if (!c.set(conf + (size_t)z * L)) { bad++; continue; } ol[z] = c.lpsi(); struct Q { int i, j, a, b; double r; }; std::vector<Q> v; c.hops(t, [&](int i, int j, int a, int b, double r) { v.push_back({i, j, a, b, r}); });
      h[0] = p->U * t[0] - t[1] - t[2] - t[3] - t[4]; for (int k = 0; k < 5; k++) h[1 + k] = p->U * t[0] * t[k]; bool ok = true;
      for (auto& q : v) { int8_t y[L]; memcpy(y, conf + (size_t)z * L, L); y[q.i] = q.a; y[q.j] = q.b; double u[5]; if (!c2.set(y)) { ok = false; break; } c2.hops(u, [](int, int, int, int, double) {}); for (int k = 0; k < 5; k++) h[1 + k] -= q.r * u[k]; }
      if (!ok) { bad++; h[0] = NAN; } } }
  return bad; }
// derivatives of log psi with respect to the inner layer of every site and spin: [n][128][6] = log field, spin mixing, hops in +y, -y, +x, -x (one image)
int esite(const Par* p, int n, const int8_t* conf, const Cls* k, float* V) { auto M = std::make_unique<Model<double>>(p); scipy_openblas_set_num_threads64_(1); int bad = 0;
  #pragma omp parallel reduction(+ : bad)
  { Multi<double> c; c.init(M.get()); std::vector<double> g(k->nP), v(C * 6);
    #pragma omp for schedule(dynamic, 4)
    for (int z = 0; z < n; z++) { std::fill(v.begin(), v.end(), 0.0); if (!c.set(conf + (size_t)z * L)) bad++; else { SITE = v.data(); grad(*c.c[0], *k, 1.0, g.data()); SITE = nullptr; } for (int q = 0; q < C * 6; q++) V[(size_t)z * C * 6 + q] = (float)v[q]; } }
  return bad; }
// 4 x 4 blocks of the smoothed G on the pairs (i, i + (dx, dy)): [nd][n][64][16], rows and columns i up, i down, j up, j down; A[n] = c0 + response
int ebond(const Par* p, int n, const int8_t* conf, int nd, const int* dxy, float* X, double* A) { auto M = std::make_unique<Model<double>>(p); scipy_openblas_set_num_threads64_(1); int bad = 0;
  #pragma omp parallel reduction(+ : bad)
  { Multi<double> c; c.init(M.get()); for (auto& q : c.c) q->light = true;
    #pragma omp for schedule(dynamic, 4)
    for (int z = 0; z < n; z++) { if (!c.set(conf + (size_t)z * L)) { bad++; A[z] = NAN; continue; } A[z] = c.c[0]->amp(); Work& w = work(); for (int d = 0; d < nd; d++) for (int i = 0; i < L; i++) { float* o = X + (((size_t)d * n + z) * L + i) * 16; int x = i / LY + dxy[2 * d], y = i % LY + dxy[2 * d + 1]; if (x < 0 || x >= LX || y < 0 || y >= LY) { memset(o, 0, 64); continue; } const int j = x * LY + y, h[4] = {i, L + i, j, L + j}; for (int a = 0; a < 4; a++) for (int b = 0; b < 4; b++) { double v = 0; for (int k = 0; k < N; k++) v += w.bT[h[a] * N + k] * w.Rg[k * C + h[b]]; o[a * 4 + b] = (float)v; } } } }
  return bad; }
// every hop of a configuration: J[n][mh][3] = from, to, spin bit; r[n][mh] = psi(x')/psi(x), nh[n] = number; S2[n] (or null) = local total spin squared for equal numbers of up and down
int elist(const Par* p, int n, const int8_t* conf, int mh, int8_t* J, float* r, int* nh, double* S2) { auto M = std::make_unique<Model<double>>(p); scipy_openblas_set_num_threads64_(1); int bad = 0;
  #pragma omp parallel reduction(+ : bad)
  { Multi<double> c; c.init(M.get());
    #pragma omp for schedule(dynamic, 2)
    for (int z = 0; z < n; z++) { nh[z] = 0; if (!c.set(conf + (size_t)z * L)) { bad++; if (S2) S2[z] = NAN; continue; } double t[5]; int k = 0; c.hops(t, [&](int i, int j, int a, int, double x) { if (k >= mh) return; int8_t* o = J + ((size_t)z * mh + k) * 3; o[0] = i; o[1] = j; o[2] = a ^ c.c[0]->s[i]; r[(size_t)z * mh + k++] = (float)x; }); nh[z] = k;
      if (S2) { const int8_t* s = c.c[0]->s; double v = 0; for (int j = 0; j < L; j++) v += s[j] == 2; for (int i = 0; i < L; i++) if (s[i] == 1) for (int j = 0; j < L; j++) if (s[j] == 2) v -= c.ratio(i, j, 2, 1); S2[z] = v; } } }
  return bad; }
// psi(x')/psi(x) for the exchange of a single up at i with a single down at j, electrons keeping their spin: r[n][64][64], 0 elsewhere (S-_i S+_j gives minus this)
int eexch(const Par* p, int n, const int8_t* conf, float* r) { auto M = std::make_unique<Model<float>>(p); scipy_openblas_set_num_threads64_(1); int bad = 0;
  #pragma omp parallel reduction(+ : bad)
  { Multi<float> c; c.init(M.get());
    #pragma omp for schedule(dynamic, 2)
    for (int z = 0; z < n; z++) { float* o = r + (size_t)z * L * L; memset(o, 0, sizeof(float) * L * L); if (!c.set(conf + (size_t)z * L)) { bad++; continue; } const int8_t* s = c.c[0]->s; for (int i = 0; i < L; i++) if (s[i] == 1) for (int j = 0; j < L; j++) if (s[j] == 2) o[i * L + j] = (float)c.ratio(i, j, 2, 1); } }
  return bad; }
// exchanges of the determinant part from single flips, per pair (one image): r[n][64][64]
int espin(const Par* p, int n, const int8_t* conf, int lev, float* r, double* sum) { auto M = std::make_unique<Model<double>>(p); scipy_openblas_set_num_threads64_(1); int bad = 0;
  #pragma omp parallel reduction(+ : bad)
  { Multi<double> c; c.init(M.get()); for (auto& q : c.c) q->light = true;
    #pragma omp for schedule(dynamic, 2)
    for (int z = 0; z < n; z++) { if (r) memset(r + (size_t)z * L * L, 0, sizeof(float) * L * L); if (!c.set(conf + (size_t)z * L)) { bad++; sum[z] = NAN; continue; } c.c[0]->sdbg = r ? r + (size_t)z * L * L : nullptr; sum[z] = c.c[0]->spinsum(lev); } }
  return bad; }
// one-body part of the response as a matrix between electrons, K = R g C^T b T: o[n][5] = response sum, tr K, tr K^2, tr K^3, c0
int ekmat(const Par* p, int n, const int8_t* conf, double* out) { auto M = std::make_unique<Model<double>>(p); scipy_openblas_set_num_threads64_(1); int bad = 0;
  #pragma omp parallel reduction(+ : bad)
  { Multi<double> c; c.init(M.get()); for (auto& q : c.c) q->light = true; AV<double> H((size_t)N * C), K_((size_t)N * N), K2((size_t)N * N);
    #pragma omp for schedule(dynamic, 4)
    for (int z = 0; z < n; z++) { double* o = out + (size_t)z * 5; if (!c.set(conf + (size_t)z * L)) { bad++; o[0] = NAN; continue; } Chain<double>& q = *c.c[0]; Work& w = work(); std::fill(H.begin(), H.end(), 0.0);
      for (int d = 0; d < 2; d++) for (int i = 0; i < L; i++) { const int b = q.bc[d * L + i]; if (b < 0) continue; const int j = i + (d ? 8 : 1), h[4] = {i, L + i, j, L + j}; const double* cf = p->cf + (size_t)(b * 16 + q.s[i] * 4 + q.s[j]) * NM; for (int u = 0; u < 4; u++) for (int v = 0; v < 4; v++) { const double g = cf[u * 4 + v]; if (g != 0) for (int k = 0; k < N; k++) H[(size_t)k * C + h[u]] += g * w.Rg[(size_t)k * C + h[v]]; } }
      gemm(0, 0, N, N, C, 1.0, H.data(), C, w.bT.data(), N, 0.0, K_.data(), N); gemm(0, 0, N, N, N, 1.0, K_.data(), N, K_.data(), N, 0.0, K2.data(), N); double t1 = 0, t2 = 0, t3 = 0; for (int a = 0; a < N; a++) { t1 += K_[a * N + a]; t2 += K2[a * N + a]; for (int b = 0; b < N; b++) t3 += K2[a * N + b] * K_[b * N + a]; } o[0] = q.cs; o[1] = t1; o[2] = t2; o[3] = t3; o[4] = p->c0; } }
  return bad; }
// bare G = T R between inner orbitals (rows annihilators, columns creators) and A: G[n][128][128]
int egmat(const Par* p, int n, const int8_t* conf, float* G, double* A) { auto M = std::make_unique<Model<double>>(p); scipy_openblas_set_num_threads64_(1); int bad = 0;
  #pragma omp parallel reduction(+ : bad)
  { Multi<double> c; c.init(M.get()); for (auto& q : c.c) q->light = true; AV<double> H((size_t)C * C);
    #pragma omp for schedule(dynamic, 4)
    for (int z = 0; z < n; z++) { if (!c.set(conf + (size_t)z * L)) { bad++; A[z] = NAN; continue; } A[z] = c.c[0]->amp(); Work& w = work(); gemm(0, 0, C, C, N, 1.0, w.T.data(), N, w.Rd.data(), C, 0.0, H.data(), C); for (int q = 0; q < C * C; q++) G[(size_t)z * C * C + q] = (float)H[q]; } }
  return bad; }
// response sums before and after every hop, image by image: q[n][ng][mh][2] = psi0_g A_g after the hop over the total psi before, A_g after; q0[n][ng][2] the same before; J, nh as in elist
int eresp(const Par* p, int n, const int8_t* conf, int mh, int8_t* J, float* q, double* q0, int* nh) { auto M = std::make_unique<Model<double>>(p); scipy_openblas_set_num_threads64_(1); int bad = 0; const int ng = p->ng;
  #pragma omp parallel reduction(+ : bad)
  { Multi<double> c; c.init(M.get());
    #pragma omp for schedule(dynamic, 2)
    for (int z = 0; z < n; z++) { nh[z] = 0; if (!c.set(conf + (size_t)z * L)) { bad++; continue; } const int8_t* s = c.c[0]->s; int k = 0; for (int g = 0; g < ng; g++) { q0[((size_t)z * ng + g) * 2] = c.w[g] / c.tot; q0[((size_t)z * ng + g) * 2 + 1] = c.c[g]->amp(); }
      for (int i = 0; i < L; i++) for (int d = 0; d < 4; d++) { int j = p->nn[4 * i + d]; if (j < 0) continue; for (int bit = 1; bit <= 2; bit++) if ((s[i] & bit) && !(s[j] & bit) && k < mh) { int8_t* o = J + ((size_t)z * mh + k) * 3; o[0] = i; o[1] = j; o[2] = bit; for (int g = 0; g < ng; g++) { double x = c.c[g]->prepare(p->perm[g * L + i], p->perm[g * L + j], s[i] ^ bit, s[j] ^ bit), f = x == 0 ? 1 : c.c[g]->factor(); float* u = q + (((size_t)z * ng + g) * mh + k) * 2; u[0] = (float)(c.w[g] / c.tot * x * f); u[1] = (float)(c.c[g]->amp() * f); } k++; } } nh[z] = k; } }
  return bad; }
void etmax(double x) { TMX = x; }
void ewin(double hi, double lo) { WHI = hi; WLO = lo; }
void ethreads(int n) { scipy_openblas_set_num_threads64_(n); }
}

// one step with the Hamiltonian: psi1(x) = psi(x) F(x), F = 1 - al u / sqrt(1 + (u / cut)^2), u = local energy of psi at x minus e0
struct Step { double al, cut, e0; double f(double e) const { const double u = e - e0; return 1 - al * u / sqrt(1 + u * u / (cut * cut)); } };
template <class A> static double spin2(A& c) { const int8_t* s = c.c[0]->s; double v = 0; for (int j = 0; j < L; j++) v += s[j] == 2; for (int i = 0; i < L; i++) if (s[i] == 1) for (int j = 0; j < L; j++) if (s[j] == 2) v -= c.ratio(i, j, 2, 1); return v; }
template <class A, class B> static bool local(A& c, B& cd, const int8_t* x, double& l, int& s, double& e) { if (!c.set(x)) return false; l = c.lpsi(); s = c.sign(); if (c.tmaxw() > TMX / 2) { if (!cd.set(x)) return false; e = cd.eloc(); } else e = c.eloc(); return true; }
extern "C" {
int estep(const Par* p, int64_t n, const int8_t* conf, const Step* q, double* ol, int* osg, double* oe) { auto M = std::make_unique<Model<float>>(p); auto M2 = std::make_unique<Model<double>>(p); scipy_openblas_set_num_threads64_(1); int bad = 0;
  #pragma omp parallel reduction(+ : bad)
  { Multi<float> c; c.init(M.get()); Multi<double> cd; cd.init(M2.get());
    #pragma omp for schedule(dynamic, 1)
    for (int64_t z = 0; z < n; z++) { double l, e; int s; if (!local(c, cd, conf + z * L, l, s, e)) { bad++; ol[z] = -INFINITY; osg[z] = 0; if (oe) oe[z] = NAN; continue; } const double F = q->f(e); ol[z] = l + log(fabs(F)); osg[z] = F < 0 ? -s : s; if (oe) oe[z] = e; } }
  return bad; }
// as estep, with q = al, cut, e0, skip: images with a share of psi(x) below `skip` are left out of the local energy (they stay in psi)
int estep4(const Par* p, int64_t n, const int8_t* conf, const double* q, double* ol, int* osg, double* oe) { auto M = std::make_unique<Model<float>>(p); auto M2 = std::make_unique<Model<double>>(p); scipy_openblas_set_num_threads64_(1); int bad = 0; const Step st{q[0], q[1], q[2]};
  #pragma omp parallel reduction(+ : bad)
  { Multi<float> c; c.init(M.get()); Multi<double> cd; cd.init(M2.get()); for (auto& u : c.c) u->light = true; for (auto& u : cd.c) u->light = true;
    #pragma omp for schedule(dynamic, 1)
    for (int64_t z = 0; z < n; z++) { if (!c.set(conf + z * L)) { bad++; ol[z] = -INFINITY; osg[z] = 0; if (oe) oe[z] = NAN; continue; } const double l = c.lpsi(); const int s = c.sign(); double e; c.choose(q[3]); if (c.tmaxon() > TMX / 2) { cd.set(conf + z * L); cd.choose(q[3]); e = cd.elocon(); } else e = c.elocon(); const double F = st.f(e); ol[z] = l + log(fabs(F)); osg[z] = F < 0 ? -s : s; if (oe) oe[z] = e; } }
  return bad; }
// psi1 = psi (1 - al (e - e0) - bs S2): one step with the Hamiltonian, and S2 = local total spin squared to take out the share with total spin 2; q = al, cut, e0, bs
int estep3(const Par* p, int64_t n, const int8_t* conf, const double* q, double* ol, int* osg, double* oe, double* os2) { auto M = std::make_unique<Model<float>>(p); auto M2 = std::make_unique<Model<double>>(p); scipy_openblas_set_num_threads64_(1); int bad = 0; const Step st{q[0], q[1], q[2]};
  #pragma omp parallel reduction(+ : bad)
  { Multi<float> c; c.init(M.get()); Multi<double> cd; cd.init(M2.get());
    #pragma omp for schedule(dynamic, 1)
    for (int64_t z = 0; z < n; z++) { const int8_t* x = conf + z * L; double l, e, s2; int s; if (!c.set(x)) { bad++; ol[z] = -INFINITY; osg[z] = 0; continue; } l = c.lpsi(); s = c.sign();
      if (c.tmaxw() > TMX / 2) { if (!cd.set(x)) { bad++; ol[z] = -INFINITY; osg[z] = 0; continue; } e = cd.eloc(); s2 = spin2(cd); } else { e = c.eloc(); s2 = spin2(c); }
      const double F = st.f(e) - q[3] * s2; ol[z] = l + log(fabs(F)); osg[z] = F < 0 ? -s : s; if (oe) oe[z] = e; if (os2) os2[z] = s2; } }
  return bad; }
// sums of psi(x')/psi(x) over the hops of one electron by each of nd distance classes (dcl[64*64], -1: none), split by the other spin on both ends: o[n][nd][4]
int ehopd(const Par* p, int n, const int8_t* conf, int nd, const int* dcl, double* o) { auto M = std::make_unique<Model<float>>(p); scipy_openblas_set_num_threads64_(1); int bad = 0;
  #pragma omp parallel reduction(+ : bad)
  { Multi<float> c; c.init(M.get());
    #pragma omp for schedule(dynamic, 2)
    for (int z = 0; z < n; z++) { double* q = o + (size_t)z * nd * 4; for (int k = 0; k < nd * 4; k++) q[k] = 0; if (!c.set(conf + (size_t)z * L)) { bad++; q[0] = NAN; continue; } const int8_t* s = c.c[0]->s;
      for (int i = 0; i < L; i++) for (int j = 0; j < L; j++) { const int d = dcl[i * L + j]; if (d < 0) continue; for (int bit = 1; bit <= 2; bit++) if ((s[i] & bit) && !(s[j] & bit)) q[d * 4 + (s[i] == 3) + 2 * (s[j] != 0)] += c.ratio(i, j, s[i] ^ bit, s[j] ^ bit); } } }
  return bad; }
// pair moves: psi(x')/psi(x) for the pair at i moved to the empty site j, summed with the sign dsg[i, j] over the classes dcl[i, j]: o[n][nd]
int epmove(const Par* p, int n, const int8_t* conf, int nd, const int* dcl, const double* dsg, double* o) { auto M = std::make_unique<Model<float>>(p); scipy_openblas_set_num_threads64_(1); int bad = 0;
  #pragma omp parallel reduction(+ : bad)
  { Multi<float> c; c.init(M.get());
    #pragma omp for schedule(dynamic, 2)
    for (int z = 0; z < n; z++) { double* q = o + (size_t)z * nd; for (int k = 0; k < nd; k++) q[k] = 0; if (!c.set(conf + (size_t)z * L)) { bad++; q[0] = NAN; continue; } const int8_t* s = c.c[0]->s;
      for (int i = 0; i < L; i++) if (s[i] == 3) for (int j = 0; j < L; j++) if (s[j] == 0 && dcl[i * L + j] >= 0) q[dcl[i * L + j]] += dsg[i * L + j] * c.ratio(i, j, 0, 3); } }
  return bad; }
// local energies of psi (e), F at x, and local energies of psi1 (e1)
int estepe(const Par* p, int64_t n, const int8_t* conf, const Step* q, double* oe, double* of, double* oe1) { auto M = std::make_unique<Model<float>>(p); auto M2 = std::make_unique<Model<double>>(p); scipy_openblas_set_num_threads64_(1); int bad = 0;
  #pragma omp parallel reduction(+ : bad)
  { Multi<float> c; c.init(M.get()); Multi<double> cd, ca; cd.init(M2.get()); ca.init(M2.get()); struct H { int i, j, a, b; double x; }; std::vector<H> v;
    #pragma omp for schedule(dynamic, 1)
    for (int64_t z = 0; z < n; z++) { const int8_t* x = conf + z * L; oe[z] = of[z] = oe1[z] = NAN; if (!cd.set(x)) { bad++; continue; } v.clear(); double t[5], e = 0; cd.hops(t, [&](int i, int j, int a, int b, double r) { v.push_back({i, j, a, b, r}); e -= r; }); e += p->U * t[0]; const double F = q->f(e); double e1 = p->U * t[0]; bool ok = true;
      for (auto& h : v) { int8_t y[L]; memcpy(y, x, L); y[h.i] = h.a; y[h.j] = h.b; double l, g; int s; if (!local(c, ca, y, l, s, g)) { ok = false; break; } e1 -= h.x * q->f(g) / F; } if (!ok) { bad++; continue; } oe[z] = e; of[z] = F; oe1[z] = e1; } }
  return bad; }
}

extern "C" {
// the same for several steps q[nq] at once: e[n], F[n][nq], e1[n][nq]
int estepm(const Par* p, int64_t n, const int8_t* conf, int nq, const Step* q, double* oe, double* of, double* oe1) { auto M = std::make_unique<Model<float>>(p); auto M2 = std::make_unique<Model<double>>(p); scipy_openblas_set_num_threads64_(1); int bad = 0;
  #pragma omp parallel reduction(+ : bad)
  { Multi<float> c; c.init(M.get()); Multi<double> cd, ca; cd.init(M2.get()); ca.init(M2.get()); struct H { int i, j, a, b; double x; }; std::vector<H> v;
    #pragma omp for schedule(dynamic, 1)
    for (int64_t z = 0; z < n; z++) { const int8_t* x = conf + z * L; oe[z] = NAN; double *f = of + z * nq, *g = oe1 + z * nq; for (int k = 0; k < nq; k++) f[k] = g[k] = NAN; if (!cd.set(x)) { bad++; continue; } v.clear(); double t[5], e = 0; cd.hops(t, [&](int i, int j, int a, int b, double r) { v.push_back({i, j, a, b, r}); e -= r; }); e += p->U * t[0]; bool ok = true; for (int k = 0; k < nq; k++) { f[k] = q[k].f(e); g[k] = p->U * t[0]; }
      for (auto& h : v) { int8_t y[L]; memcpy(y, x, L); y[h.i] = h.a; y[h.j] = h.b; double l, u; int s; if (!local(c, ca, y, l, s, u)) { ok = false; break; } for (int k = 0; k < nq; k++) g[k] -= h.x * q[k].f(u) / f[k]; } if (!ok) { bad++; continue; } oe[z] = e; } }
  return bad; }
}

extern "C" {
// everything a factor may depend on, at x (row 0) and at its neighbours (rows 1..nh): o[n][mh + 1][K], K = 3 + 3 ng: ratio psi(x')/psi(x), log|psi|, pairs, then for each image psi_g / psi, local energy without U, response amplitude
int edata(const Par* p, int64_t n, const int8_t* conf, int mh, float* o, int* nh) { auto M = std::make_unique<Model<float>>(p); auto M2 = std::make_unique<Model<double>>(p); scipy_openblas_set_num_threads64_(1); int bad = 0; const int ng = p->ng, K = 3 + 3 * ng;
  #pragma omp parallel reduction(+ : bad)
  { Multi<float> c; c.init(M.get()); Multi<double> cd, ca; cd.init(M2.get()); ca.init(M2.get()); struct H { int i, j, a, b; double x; }; std::vector<H> v;
    auto row = [&](auto& q, float* r, double x) { r[0] = (float)x; r[1] = (float)q.lpsi(); const int8_t* s = q.c[0]->s; int np = 0; for (int i = 0; i < L; i++) np += s[i] == 3; r[2] = np; for (int g = 0; g < ng; g++) { double e = 0; for (int i = 0; i < L; i++) for (int d = 0; d < 4; d++) { int j = p->nn[4 * i + d]; if (j < 0) continue; for (int bit = 1; bit <= 2; bit++) if ((s[i] & bit) && !(s[j] & bit)) { double z = q.c[g]->prepare(p->perm[g * L + i], p->perm[g * L + j], s[i] ^ bit, s[j] ^ bit); if (z != 0) z *= q.c[g]->factor(); e -= z; } } r[3 + 3 * g] = (float)(q.w[g] / q.tot); r[4 + 3 * g] = (float)e; r[5 + 3 * g] = (float)q.c[g]->amp(); } };
    #pragma omp for schedule(dynamic, 1)
    for (int64_t z = 0; z < n; z++) { const int8_t* x = conf + z * L; nh[z] = 0; if (!cd.set(x)) { bad++; continue; } v.clear(); double t[5]; cd.hops(t, [&](int i, int j, int a, int b, double r) { v.push_back({i, j, a, b, r}); }); float* u = o + z * (mh + 1) * K; row(cd, u, 1.0); int k = 0;
      for (auto& h : v) { if (k >= mh) break; int8_t y[L]; memcpy(y, x, L); y[h.i] = h.a; y[h.j] = h.b; k++; if (!c.set(y)) { k = 0; break; } if (c.tmaxw() > TMX / 2) { if (!ca.set(y)) { k = 0; break; } row(ca, u + k * K, h.x); } else row(c, u + k * K, h.x); } if (!k) bad++; nh[z] = k; } }
  return bad; }
}

extern "C" {
// O[n][nP] = d log|psi| / d theta at x, G[n][nP] = sum over hops of ratio (O(x') - O(x))
int egradn(const Par* p, int64_t n, const int8_t* conf, const Cls* k, float* O, float* G) { auto M2 = std::make_unique<Model<double>>(p); scipy_openblas_set_num_threads64_(1); int bad = 0; const int nP = k->nP;
  #pragma omp parallel reduction(+ : bad)
  { Multi<double> cd, ca; cd.init(M2.get()); ca.init(M2.get()); for (auto& q : ca.c) q->light = true; struct H { int i, j, a, b; double x; }; std::vector<H> v; std::vector<double> g0(nP), g(nP), t0(nP);
    auto full = [&](Multi<double>& c, double f, double* o) { for (int q = 0; q < c.ng; q++) { if (c.ng > 1) c.c[q]->refresh(); grad(*c.c[q], *k, f * c.w[q] / c.tot, o); if (k->chi && k->chi[q] >= 0) o[k->chi[q]] += f * c.w[q] / c.tot / p->chi[q]; } };
    #pragma omp for schedule(dynamic, 1)
    for (int64_t z = 0; z < n; z++) { const int8_t* x = conf + z * L; float *o = O + z * nP, *h = G + z * nP; memset(o, 0, sizeof(float) * nP); memset(h, 0, sizeof(float) * nP); if (!cd.set(x)) { bad++; continue; } v.clear(); double t[5], R = 0; cd.hops(t, [&](int i, int j, int a, int b, double r) { v.push_back({i, j, a, b, r}); R += r; }); std::fill(g0.begin(), g0.end(), 0.0); std::fill(g.begin(), g.end(), 0.0); bool ok = true; if (!ca.set(x)) { bad++; continue; } full(ca, 1.0, g0.data());
      for (auto& q : v) { int8_t y[L]; memcpy(y, x, L); y[q.i] = q.a; y[q.j] = q.b; if (!ca.set(y)) { ok = false; break; } full(ca, q.x, g.data()); } if (!ok) { bad++; continue; } for (int q = 0; q < nP; q++) { o[q] = (float)g0[q]; h[q] = (float)(g[q] - R * g0[q]); } } }
  return bad; }
}

extern "C" {
// for training with the step in place, psi1 = psi F, F = 1 - al (e - e0): e, F, e1 and a[n][nP] = d psi1 / d theta / psi = O F + al sum over hops of ratio (O(x') - O(x)), the last sum from every stride-th hop
int etrain(const Par* p, int64_t n, const int8_t* conf, const Step* q, int stride, uint64_t seed, const Cls* k, double* oe, double* of, double* oe1, float* a) { auto M = std::make_unique<Model<float>>(p); auto M2 = std::make_unique<Model<double>>(p); scipy_openblas_set_num_threads64_(1); int bad = 0; const int nP = k->nP;
  #pragma omp parallel reduction(+ : bad)
  { Multi<float> c; c.init(M.get()); Multi<double> cd, ca, cg; cd.init(M2.get()); ca.init(M2.get()); cg.init(M2.get()); for (auto& u : cg.c) u->light = true; struct H { int i, j, a, b; double x; }; std::vector<H> v; std::vector<double> g0(nP), g(nP);
    auto full = [&](Multi<double>& u, double f, double* o) { for (int b = 0; b < u.ng; b++) { if (u.ng > 1) u.c[b]->refresh(); grad(*u.c[b], *k, f * u.w[b] / u.tot, o); } };
    #pragma omp for schedule(dynamic, 1)
    for (int64_t z = 0; z < n; z++) { const int8_t* x = conf + z * L; float* o = a + z * nP; oe[z] = of[z] = oe1[z] = NAN; memset(o, 0, sizeof(float) * nP); if (!cd.set(x)) { bad++; continue; } v.clear(); double t[5], e = 0; cd.hops(t, [&](int i, int j, int a_, int b, double r) { v.push_back({i, j, a_, b, r}); e -= r; }); e += p->U * t[0]; const double F = 1 - q->al * (e - q->e0); double e1 = p->U * t[0] * F; std::fill(g0.begin(), g0.end(), 0.0); std::fill(g.begin(), g.end(), 0.0); bool ok = cg.set(x); if (ok) full(cg, 1.0, g0.data()); double R = 0; int at = (int)((seed + (uint64_t)z * 7919) % stride), y_ = 0;
      for (auto& h : v) { if (!ok) break; int8_t y[L]; memcpy(y, x, L); y[h.i] = h.a; y[h.j] = h.b; double l, u; int s; if (!local(c, ca, y, l, s, u)) { ok = false; break; } e1 -= h.x * (1 - q->al * (u - q->e0)); if (y_++ % stride == at) { if (!cg.set(y)) { ok = false; break; } full(cg, h.x * stride, g.data()); R += h.x * stride; } }
      if (!ok) { bad++; continue; } oe[z] = e; of[z] = F; oe1[z] = e1 / F; for (int b = 0; b < nP; b++) o[b] = (float)(g0[b] * F + q->al * (g[b] - R * g0[b])); } }
  return bad; }
}
