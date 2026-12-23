// log psi of a propagator-backflow state for the QMBL verifier (python host state): batches of int8 configurations
// (n, 2 L), down occupations first. Each row is evaluated from a nearby configuration whose matrices are kept: the
// same row of the previous batch (Markov chains) or the common parent of neighbouring rows (connected configurations).
// A row that is far from both is computed from scratch. All in double precision.
// VMC engine for propagator-backflow states:  psi(x) = sign * J(x) * det M_up(x) * det M_dn(x),
//   M_s[k][m] = sum_a B_s[r_k, a; c(r_k), x_a] D_s[a](x) Phi_s[a][m],   r_k the sites of the N_s electrons of spin s,
//   c = 1 when r_k is doubly occupied, x_a the state of the target site a ("gate"),
//   log D_s[a](x) = h0_s[a][x_a] + sum_d h_s[a][d][x_a][x_nb(a,d)]          (local field, any table)
//   With mix = 1 there is one determinant over both spins: Phi is (2 L, N_up + N_dn) and its orbitals may mix up and down
//   (stripe order in the x-y plane); rows of spin s only reach the spin-s half of Phi through B_s D_s.
//   With mix = 1 the site factor D_s[a] also has a spin-mixing part: a row of spin s reaches the other half of Phi through
//   B_s D_s[a] X_s[a],  X_s[a] = e0_s[a][x_a] + sum_d e_s[a][d][x_a][x_nb(a,d)]   (a transverse field that reacts to the electrons).
//   log J = 1/2 (q w q + s u s + p v p) + sum_a t0[a][x_a] + sum_{a,d} t[a][d][x_a][x_nb(a,d)] + sum_a cn[x_a; doublons, holes, parallel spins on its four neighbours]
// B is short ranged (KB slots per site). States: 0 empty, 1 up, 2 down, 3 both. q = n - 1, s = n_up - n_dn, p = q^2.
// Kept per spin: T[k][a] = sum_m Phi[a][m] Minv[m][k]. A change of the field on sites A and of one row is a
// determinant of size |A| + 1 and a rank |A| + 1 update of T. A row whose own class changes counts as a changed row.
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#include <algorithm>
#include <omp.h>
typedef int64_t I;
extern "C" {
void scipy_cblas_sgemm64_(int, int, int, I, I, I, float, const float*, I, const float*, I, float, float*, I);
void scipy_cblas_dgemm64_(int, int, int, I, I, I, double, const double*, I, const double*, I, double, double*, I);
void scipy_dgetrf_64_(const I*, const I*, double*, const I*, I*, I*);
void scipy_dgetri_64_(const I*, double*, const I*, const I*, double*, const I*, I*);
void scipy_openblas_set_num_threads64_(int);
}
static inline void gemm(int ta, int tb, I m, I n, I k, float a, const float* A, I la, const float* B, I lb, float b, float* C, I lc) { scipy_cblas_sgemm64_(101, ta ? 112 : 111, tb ? 112 : 111, m, n, k, a, A, la, B, lb, b, C, lc); }
static inline void gemm(int ta, int tb, I m, I n, I k, double a, const double* A, I la, const double* B, I lb, double b, double* C, I lc) { scipy_cblas_dgemm64_(101, ta ? 112 : 111, tb ? 112 : 111, m, n, k, a, A, la, B, lb, b, C, lc); }
struct Rng { uint64_t s[4]; static uint64_t rotl(uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
  uint64_t next() { uint64_t a = rotl(s[1] * 5, 7) * 9, t = s[1] << 17; s[2] ^= s[0]; s[3] ^= s[1]; s[1] ^= s[2]; s[0] ^= s[3]; s[2] ^= t; s[3] = rotl(s[3], 45); return a; }
  double uni() { return (next() >> 11) * 0x1.0p-53; } int below(int n) { return (int)(((__uint128_t)next() * (uint64_t)n) >> 64); }
  void seed(uint64_t x) { for (int i = 0; i < 4; i++) { x += 0x9e3779b97f4a7c15ULL; uint64_t z = x; z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL; z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL; s[i] = z ^ (z >> 31); } } };
static inline int up(int s) { return s & 1; } static inline int dn(int s) { return (s >> 1) & 1; }
static inline int Q(int s) { return up(s) + dn(s) - 1; } static inline int Sz(int s) { return up(s) - dn(s); } static inline int Pd(int s) { return s == 0 || s == 3; }
static const int RM = 80;
struct Pars {                            // plain pointers from Python
  int L, N[2], K, KB, mix; double U; const int *nn, *nb, *nbB;      // hop neighbours (L,4), field neighbours (L,K), B slots (L,KB)
  const double *Phi[2], *B, *h0, *h, *w, *u, *v, *t0, *t, *e0, *e, *cn;      // Phi (L,N), B (2,L,KB,2,4), h0 (2,L,4), h (2,L,K,4,4), t0 (L,4), t (L,K,4,4), e0 (2,L,4), e (2,L,K,4,4), cn (375)
};
struct Model : Pars { std::vector<int> rBi, rBo; std::vector<std::vector<std::pair<int, int>>> rnb, rB;   // rB[a]: (i, slot) with nbB[i][slot] = a
  bool gated, counted; std::vector<double> cB, cht;      // tables with equal sites merged: cB[repB[t][i]][slot][8]; cht[rep][K][16] for h, e (per spin) and t
  std::vector<int> repB, repH, repE, repT; std::vector<double> tB, tH, tE, tT;
  static void merge(const double* a, int n, size_t w, std::vector<int>& rep, std::vector<double>& tab) { rep.resize(n); tab.clear(); int m = 0; for (int i = 0; i < n; i++) { int f = -1; for (int j = 0; j < m; j++) if (!memcmp(&tab[(size_t)j * w], a + (size_t)i * w, w * 8)) { f = j; break; } if (f < 0) { tab.insert(tab.end(), a + (size_t)i * w, a + (size_t)(i + 1) * w); f = m++; } rep[i] = f; } }
  const double* rowB(int t, int i) const { return &tB[(size_t)repB[t * L + i] * KB * 8]; }
  const double* rowH(int t, int i) const { return &tH[(size_t)repH[t * L + i] * K * 16]; }
  const double* rowE(int t, int i) const { return &tE[(size_t)repE[t * L + i] * K * 16]; }
  const double* rowT(int i) const { return &tT[(size_t)repT[i] * K * 16]; }
  double bv(int t, int i, int d, int c, int xa) const { return rowB(t, i)[d * 8 + 4 * c + xa]; }
  void flat() { rBi.assign((size_t)L * KB, 0); rBo = rBi; for (int j = 0; j < L; j++) { if ((int)rB[j].size() != KB) abort(); for (int d = 0; d < KB; d++) { rBi[j * KB + d] = rB[j][d].first; rBo[j * KB + d] = rB[j][d].second * 8; } } }
  void prep() { merge(B, 2 * L, (size_t)KB * 8, repB, tB); merge(h, 2 * L, (size_t)K * 16, repH, tH); merge(t, L, (size_t)K * 16, repT, tT); if (mix) merge(e, 2 * L, (size_t)K * 16, repE, tE); rnb.resize(L); rB.resize(L); for (int j = 0; j < L; j++) { for (int d = 0; d < K; d++) rnb[nb[j * K + d]].push_back({j, d}); for (int d = 0; d < KB; d++) rB[nbB[j * KB + d]].push_back({j, d}); }
    counted = false; for (int q = 0; q < 375; q++) counted |= cn[q] != 0; if (counted && !K) abort();
    flat(); gated = false; for (size_t q = 0; q < (size_t)2 * L * KB && !gated; q++) for (int e = 1; e < 8; e++) if (B[8 * q + e] != B[8 * q]) { gated = true; break; } } };
template <class R> struct Side { int L, N, t0, t1, off[2]; std::vector<R> T; std::vector<int> at; double logdet; int sg;      // L: columns of T; at[k] = site + spin * L0
  int nA, A[RM], As[RM], At[RM]; int Aq[RM]; int nr, rt[4], rk[4], ro[4], rn[4], rc[4]; int r; double det; std::vector<R> U, V, X; bool touched;   // changed columns A (site As, spin At); changed rows
  int nk; int kn[RM * 8]; int cs[RM], ce[RM], cw[RM]; int ci[RM * 30]; R cv[2][RM * 30]; int sw; alignas(64) R St[(RM + 16) * (RM + 16)]; double nrow[4][64]; int nsite[4][64]; int nrw; };
template <class R> struct Chain {
  const Model* m; int L, ns; std::vector<int8_t> s; Side<R> z[2]; std::vector<int> idx; std::vector<double> D, ld0; std::vector<double> fq, fs, fp, M, Mi, W; std::vector<I> piv; std::vector<double> work; double lj; Rng r; long acc = 0, prop = 0; int a, b, na, nb_; double dj; std::vector<int> mark; std::vector<double> XX; int nc, cand[2 * RM]; double nl[2][2 * RM], nD[2][2 * RM], nX[2][2 * RM]; bool chg[2 * RM];
  void init(const Model* m_) { m = m_; L = m->L; s.assign(L, 0); fq.assign(L, 0); fs = fq; fp = fq; mark.assign(L, 0); idx.assign(2 * L, -1); D.assign(2 * L, 0); ld0 = D; XX = D; ns = m->mix ? 1 : 2;
    for (int q = 0; q < ns; q++) { auto& c = z[q]; c.t0 = q; c.t1 = m->mix ? 1 : q; c.L = m->mix ? 2 * L : L; c.N = m->mix ? m->N[0] + m->N[1] : m->N[q]; c.off[0] = 0; c.off[1] = m->mix ? L : 0; c.T.assign((size_t)c.N * c.L, 0); c.at.assign(c.N, 0); c.U.assign((size_t)RM * c.L, 0); c.V.assign((size_t)RM * c.N, 0); c.X = c.V; } }
  double field(int t, int i, const int8_t* st) const { double x = m->h0[(t * L + i) * 4 + st[i]]; const double* h = m->rowH(t, i) + 4 * st[i]; for (int d = 0; d < m->K; d++) x += h[16 * d + st[m->nb[i * m->K + d]]]; return x; }
  double xfield(int t, int i, const int8_t* st) const { double x = m->e0[(t * L + i) * 4 + st[i]]; const double* h = m->rowE(t, i) + 4 * st[i]; for (int d = 0; d < m->K; d++) x += h[16 * d + st[m->nb[i * m->K + d]]]; return x; }
  int ccode(int i, const int8_t* st) const { int x = st[i], d = 0, h = 0, p = 0; const int* n = m->nn + 4 * i; for (int q = 0; q < 4; q++) { int y = st[n[q]]; d += y == 3; h += y == 0; p += y == x; } bool one = x == 1 || x == 2; return (((one ? 2 : x == 3) * 5 + d) * 5 + h) * 5 + (one ? p : 0); }
  double jlocal() const { double x = 0; for (int i = 0; i < L; i++) { x += m->cn[ccode(i, s.data())]; x += m->t0[4 * i + s[i]]; const double* h = m->rowT(i) + 4 * s[i]; for (int d = 0; d < m->K; d++) x += h[16 * d + s[m->nb[i * m->K + d]]]; } return x; }
  bool refresh() {
    std::fill(idx.begin(), idx.end(), -1); for (int t = 0; t < 2; t++) for (int i = 0; i < L; i++) { ld0[t * L + i] = field(t, i, s.data()); D[t * L + i] = exp(ld0[t * L + i]); if (m->mix) XX[t * L + i] = xfield(t, i, s.data()); }
    for (int h = 0; h < ns; h++) { auto& c = z[h]; int N = c.N, k = 0; for (int t = c.t0; t <= c.t1; t++) for (int i = 0; i < L; i++) if (s[i] >> t & 1) { if (k >= N) return false; c.at[k] = t * L + i; idx[t * L + i] = k++; } if (k != N) return false;
      M.resize((size_t)N * N); piv.resize(std::max((int)piv.size(), N)); std::fill(M.begin(), M.end(), 0.0); const double* P = m->Phi[h];
      for (int q = 0; q < N; q++) { int t = c.at[q] / L, i = c.at[q] % L; for (int d = 0; d < m->KB; d++) { int j = m->nbB[i * m->KB + d]; double x = m->bv(t, i, d, s[i] == 3, s[j]) * D[t * L + j]; if (x == 0) continue; double* o = &M[(size_t)q * N]; const double* p = P + (size_t)(j + c.off[t]) * N; for (int y = 0; y < N; y++) o[y] += x * p[y]; if (m->mix) { double x2 = x * XX[t * L + j]; const double* p2 = P + (size_t)(j + c.off[1 - t]) * N; for (int y = 0; y < N; y++) o[y] += x2 * p2[y]; } } }
      I n = N, info; scipy_dgetrf_64_(&n, &n, M.data(), &n, piv.data(), &info); if (info) return false; c.logdet = 0; c.sg = 1; for (int i = 0; i < N; i++) { double d = M[(size_t)i * N + i]; c.logdet += log(fabs(d)); if (d < 0) c.sg = -c.sg; if (piv[i] != i + 1) c.sg = -c.sg; }
      if (work.size() < 64 * (size_t)N) work.resize(64 * (size_t)N); I lw = work.size(); scipy_dgetri_64_(&n, M.data(), &n, piv.data(), work.data(), &lw, &info); if (info) return false;
      W.resize((size_t)N * c.L); gemm(1, 1, N, c.L, N, 1.0, M.data(), N, P, N, 0.0, W.data(), c.L);      // M now holds Minv row major [m][k]; T[k][a] = sum_m Minv[m][k] Phi[a][m]
      for (size_t q = 0; q < (size_t)N * c.L; q++) c.T[q] = (R)W[q]; }
    lj = jlocal(); for (int i = 0; i < L; i++) { double x = 0, y = 0, q = 0; const double *w = m->w + (size_t)i * L, *u = m->u + (size_t)i * L, *v = m->v + (size_t)i * L; for (int j = 0; j < L; j++) { x += w[j] * Q(s[j]); y += u[j] * Sz(s[j]); q += v[j] * Pd(s[j]); } fq[i] = x; fs[i] = y; fp[i] = q; lj += 0.5 * (x * Q(s[i]) + y * Sz(s[i]) + q * Pd(s[i])); }
    return true; }
  double prepare(int a_, int b_, int na_, int nb2) {        // sites a, b take the states na, nb
    a = a_; b = b_; na = na_; nb_ = nb2; int oa = s[a], ob = s[b]; int8_t* st = s.data(); const int K = m->K; nc = 0; cand[nc++] = a; cand[nc++] = b;
    for (int e = 0; e < 2; e++) for (auto& x : m->rnb[e ? b : a]) { int j = x.first; bool seen = false; for (int c = 0; c < nc; c++) if (cand[c] == j) { seen = true; break; } if (!seen) { cand[nc++] = j; if (nc >= RM - 1) abort(); } }
    double dl = m->t0[4 * a + na] - m->t0[4 * a + oa] + m->t0[4 * b + nb2] - m->t0[4 * b + ob];
    double dh[2][2 * RM], dx[2][2 * RM]; const bool mix = m->mix; bool eq = oa == na && ob == nb2; (void)eq;
    for (int c = 0; c < nc; c++) { int j = cand[c]; const int* bn = &m->nb[j * K];
      if (c < 2) { double o = 0; const double* h = m->rowT(j) + 4 * st[j]; for (int d = 0; d < K; d++) o += h[16 * d + st[bn[d]]]; dl -= o; dh[0][c] = -ld0[j]; dh[1][c] = -ld0[L + j]; dx[0][c] = dx[1][c] = 0; }
      else { dh[0][c] = dh[1][c] = dx[0][c] = dx[1][c] = 0; int o = st[j]; for (int d = 0; d < K; d++) { int e0, e1; if (bn[d] == a) { e0 = oa; e1 = na; } else if (bn[d] == b) { e0 = ob; e1 = nb2; } else continue; for (int t = 0; t < 2; t++) { const double* h = m->rowH(t, j) + d * 16 + 4 * o; dh[t][c] += h[e1] - h[e0]; if (mix) { const double* g = m->rowE(t, j) + d * 16 + 4 * o; dx[t][c] += g[e1] - g[e0]; } } const double* h = m->rowT(j) + d * 16 + 4 * o; dl += h[e1] - h[e0]; } } }
    if (m->counted) for (int q = 0; q < nc; q++) dl -= m->cn[ccode(cand[q], st)];
    st[a] = na; st[b] = nb2;
    if (m->counted) for (int q = 0; q < nc; q++) dl += m->cn[ccode(cand[q], st)];
    for (int c = 0; c < 2; c++) { int j = cand[c]; const int* bn = &m->nb[j * K]; const double* h = m->rowT(j) + 4 * st[j]; for (int d = 0; d < K; d++) dl += h[16 * d + st[bn[d]]]; dh[0][c] += field(0, j, st); dh[1][c] += field(1, j, st); if (mix) for (int t = 0; t < 2; t++) dx[t][c] = xfield(t, j, st) - XX[t * L + j]; }
    st[a] = oa; st[b] = ob;
    auto quad = [&](const double* w, const double* f, int xa, int xb) { return xa * f[a] + xb * f[b] + 0.5 * (xa * xa * w[(size_t)a * L + a] + xb * xb * w[(size_t)b * L + b]) + xa * xb * w[(size_t)a * L + b]; };
    dj = dl + quad(m->w, fq.data(), Q(na) - Q(oa), Q(nb2) - Q(ob)) + quad(m->u, fs.data(), Sz(na) - Sz(oa), Sz(nb2) - Sz(ob)) + quad(m->v, fp.data(), Pd(na) - Pd(oa), Pd(nb2) - Pd(ob));
    double rat = exp(dj); const bool sw = m->gated;
    for (int c = 0; c < nc; c++) { bool any = false; for (int t = 0; t < 2; t++) { int g = t * L + cand[c]; bool u = fabs(dh[t][c]) > 1e-14; nl[t][c] = ld0[g] + dh[t][c]; nD[t][c] = u ? exp(nl[t][c]) : D[g]; nX[t][c] = mix ? XX[g] + dx[t][c] : 0; any |= u || (mix && fabs(dx[t][c]) > 1e-14); } chg[c] = any || (c < 2 && sw && (c ? ob != nb2 : oa != na)); }
    for (int h = 0; h < ns; h++) { auto& c = z[h]; c.nr = c.nA = 0; for (int t = c.t0; t <= c.t1; t++) { int xa = oa >> t & 1, xb = ob >> t & 1, ya = na >> t & 1;
        auto addrow = [&](int o, int n, int cl) { int q = c.nr++; c.rt[q] = t; c.rk[q] = idx[t * L + o]; c.ro[q] = o; c.rn[q] = n; c.rc[q] = cl; };
        if (xa != ya) { if (xa == xb) { fprintf(stderr, "bad move\n"); abort(); } if (xa) addrow(a, b, nb2 == 3); else addrow(b, a, na == 3); }
        else if (m->gated) { if (xa && (oa == 3) != (na == 3)) addrow(a, a, na == 3); if (xb && (ob == 3) != (nb2 == 3)) addrow(b, b, nb2 == 3); }
        for (int q = 0; q < nc; q++) if (mix ? chg[q] : (fabs(dh[t][q]) > 1e-14 || (q < 2 && sw && (q ? ob != nb2 : oa != na)))) { int w = c.nA++; if (w >= RM - 5) abort(); c.As[w] = cand[q]; c.At[w] = t; c.A[w] = cand[q] + c.off[t]; c.Aq[w] = q; } }
      c.r = c.nA + c.nr; c.touched = c.r > 0; if (!c.r) { c.det = 1; continue; } rat *= small(h); if (rat == 0) return 0; }
    return rat; }
  int newstate(int j) const { return j == a ? na : j == b ? nb_ : s[j]; }
  // S = 1 + V Minv U with U = [changed columns outside the changed rows, unit vectors of the changed rows], V = [Phi_A ; (new row - old row) Phi]
  double small(int h) { auto& c = z[h]; int n = c.r, A = c.nA; const int KB = m->KB; static thread_local std::vector<int> pos; if ((int)pos.size() < c.N) pos.assign(c.N, -1); c.nk = 0; int nz = 0;
    const bool mix = m->mix; const int k0 = c.nr > 0 ? c.rk[0] : -2, k1 = c.nr > 1 ? c.rk[1] : -2, k2 = c.nr > 2 ? c.rk[2] : -2, k3 = c.nr > 3 ? c.rk[3] : -2; int* ps = pos.data(); const int half = mix ? A / 2 : A;
    // columns of one site share their rows: with mix, column y is (site, up) and y + A / 2 is (site, down)
    for (int y = 0; y < half; y++) { int j = c.As[y], w = c.Aq[y]; const int x0 = s[j], x1 = newstate(j); const int *ri = &m->rBi[j * KB], *ro = &m->rBo[j * KB]; c.cs[y] = nz; c.cw[y] = 0; if (mix) { c.cs[y + half] = nz; c.cw[y + half] = 1; }
      for (int t = mix ? 0 : c.At[y]; t <= (mix ? 1 : c.At[y]); t++) { const double D0 = D[t * L + j], D1 = nD[t][w], E0 = mix ? D0 * XX[t * L + j] : 0, E1 = mix ? D1 * nX[t][w] : 0; const int* ix = &idx[t * L]; const int vd = mix ? t : 0;
        for (int d = 0; d < KB; d++) { const int i = ri[d], k = ix[i]; if (k < 0 || k == k0 || k == k1 || k == k2 || k == k3) continue; const double* bb = m->rowB(t, i) + ro[d] + 4 * (s[i] == 3); const double b1 = bb[x1], b0 = bb[x0]; int q = ps[k]; if (q < 0) { q = ps[k] = c.nk; c.kn[c.nk++] = k; }
          c.ci[nz] = q; c.cv[vd][nz] = (R)(b1 * D1 - b0 * D0); c.cv[1 - vd][nz] = (R)(b1 * E1 - b0 * E0); nz++; } }
      c.ce[y] = nz; if (mix) c.ce[y + half] = nz; }
    for (int q = 0; q < c.nk; q++) pos[c.kn[q]] = -1;
    c.nrw = mix ? 2 * KB : KB; for (int q = 0; q < c.nr; q++) { int j = c.rn[q], t = c.rt[q]; for (int d = 0; d < KB; d++) { int e = m->nbB[j * KB + d], w = -1; for (int u = 0; u < nc; u++) if (cand[u] == e) { w = u; break; } double Dn = w < 0 ? D[t * L + e] : nD[t][w]; double v = m->bv(t, j, d, c.rc[q], newstate(e)) * Dn; c.nsite[q][d] = e + c.off[t]; c.nrow[q][d] = v; if (mix) { c.nsite[q][KB + d] = e + c.off[1 - t]; c.nrow[q][KB + d] = v * (w < 0 ? XX[t * L + e] : nX[t][w]); } } }
    alignas(64) static thread_local R TT[(RM * 4 + 2) * RM]; const int w = (n + 15) & ~15; R* tt = TT; if (c.nk > RM * 4) abort();
    alignas(64) R nr_[4][64]; for (int q = 0; q < c.nr; q++) for (int d = 0; d < c.nrw; d++) nr_[q][d] = (R)c.nrow[q][d];
    const int* cA = c.A; const int nrw = c.nrw, nrr = c.nr;
    auto fill = [&](int k, R* o) { const R* Tk = &c.T[(size_t)k * c.L];
      #pragma omp simd
      for (int x = 0; x < A; x++) o[x] = Tk[cA[x]];
      for (int q = 0; q < nrr; q++) { R v = 0; const int* nsq = c.nsite[q]; const R* nq = nr_[q];
        #pragma omp simd reduction(+ : v)
        for (int d = 0; d < nrw; d++) v += nq[d] * Tk[nsq[d]];
        o[A + q] = v; } };
    for (int q = 0; q < c.nk; q++) fill(c.kn[q], tt + (size_t)q * w);
    R* S = c.St; c.sw = w; alignas(64) R SS[(RM + 16) * (RM + 16)];                                    // S transposed: S[y][x], columns contiguous
    typedef R V __attribute__((vector_size(64))); const int nv = 64 / sizeof(R), nb = w / nv;
    for (int y = 0; y < A; y++) { V* o = (V*)(S + (size_t)y * w); const int l0 = c.cs[y], l1 = c.ce[y]; const R* cv = c.cv[c.cw[y]]; const int* ci = c.ci; int b = 0;
      for (; b + 3 <= nb; b += 3) { V v0 = {}, v1 = {}, v2 = {}; for (int l = l0; l < l1; l++) { const V* p = (const V*)(tt + (size_t)ci[l] * w) + b; const R f = cv[l]; v0 += f * p[0]; v1 += f * p[1]; v2 += f * p[2]; } o[b] = v0; o[b + 1] = v1; o[b + 2] = v2; }
      for (; b < nb; b++) { V v0 = {}; for (int l = l0; l < l1; l++) v0 += cv[l] * ((const V*)(tt + (size_t)ci[l] * w))[b]; o[b] = v0; }
      S[(size_t)y * w + y] += 1; }
    for (int q = 0; q < c.nr; q++) fill(c.rk[q], S + (size_t)(A + q) * w);
    memcpy(SS, S, sizeof(R) * (size_t)n * w); S = SS;
    double det = 1; for (int q = 0; q < n; q++) { int p = q; for (int x = q + 1; x < n; x++) if (std::fabs(S[x * w + q]) > fabs(S[p * w + q])) p = x; if (S[p * w + q] == 0) { det = 0; break; } if (p != q) { det = -det; for (int y = q; y < n; y++) std::swap(S[q * w + y], S[p * w + y]); } det *= S[q * w + q]; const R id = 1 / S[q * w + q]; const R* sq = S + q * w; const int y0 = (q + 1) & ~15;
        for (int x = q + 1; x < n; x++) { R* sx = S + x * w; const R f = sx[q] * id;
            #pragma omp simd aligned(sx, sq : 64)
            for (int y = y0; y < w; y++) sx[y] -= f * sq[y]; } }
    c.det = det; return det; }
  void accept() {
    for (int h = 0; h < ns; h++) { auto& c = z[h]; if (!c.touched) continue; int n = c.r, A = c.nA, N = c.N, Lc = c.L; double S[RM * RM], Si[RM * RM]; for (int y = 0; y < n; y++) for (int x = 0; x < n; x++) S[x * n + y] = c.St[(size_t)y * c.sw + x]; for (int x = 0; x < n * n; x++) Si[x] = 0; for (int x = 0; x < n; x++) Si[x * n + x] = 1;
      for (int q = 0; q < n; q++) { int p = q; for (int x = q + 1; x < n; x++) if (fabs(S[x * n + q]) > fabs(S[p * n + q])) p = x; if (p != q) for (int y = 0; y < n; y++) { std::swap(S[q * n + y], S[p * n + y]); std::swap(Si[q * n + y], Si[p * n + y]); } double id = 1 / S[q * n + q]; for (int y = 0; y < n; y++) { S[q * n + y] *= id; Si[q * n + y] *= id; } for (int x = 0; x < n; x++) if (x != q) { double f = S[x * n + q]; if (f != 0) for (int y = 0; y < n; y++) { S[x * n + y] -= f * S[q * n + y]; Si[x * n + y] -= f * Si[q * n + y]; } } }
      // U[y][a] = sum_k T[k][a] (changed column y)[k] ; V[x][k] = (V Minv)[x][k]
      for (int y = 0; y < A; y++) { R* o = &c.U[(size_t)y * Lc]; memset(o, 0, sizeof(R) * Lc); const R* cv = c.cv[c.cw[y]]; for (int l = c.cs[y]; l < c.ce[y]; l++) { R x = cv[l]; const R* Tk = &c.T[(size_t)c.kn[c.ci[l]] * Lc];
          #pragma omp simd
          for (int q = 0; q < Lc; q++) o[q] += x * Tk[q]; } }
      for (int q = 0; q < c.nr; q++) memcpy(&c.U[(size_t)(A + q) * Lc], &c.T[(size_t)c.rk[q] * Lc], sizeof(R) * Lc);
      for (int k = 0; k < N; k++) { const R* Tk = &c.T[(size_t)k * Lc]; for (int x = 0; x < A; x++) c.V[(size_t)x * N + k] = Tk[c.A[x]]; for (int q = 0; q < c.nr; q++) { double v = 0; for (int d = 0; d < c.nrw; d++) v += c.nrow[q][d] * Tk[c.nsite[q][d]]; c.V[(size_t)(A + q) * N + k] = (R)(v - (k == c.rk[q])); } }
      R Sr[RM * RM]; for (int x = 0; x < n * n; x++) Sr[x] = (R)Si[x]; gemm(0, 0, n, N, n, (R)1, Sr, n, c.V.data(), N, (R)0, c.X.data(), N); gemm(1, 0, N, Lc, n, (R)-1, c.X.data(), N, c.U.data(), Lc, (R)1, c.T.data(), Lc);
      c.logdet += log(fabs(c.det)); if (c.det < 0) c.sg = -c.sg; for (int q = 0; q < c.nr; q++) if (c.ro[q] != c.rn[q]) { int o = c.rt[q] * L; idx[o + c.ro[q]] = -1; idx[o + c.rn[q]] = c.rk[q]; c.at[c.rk[q]] = o + c.rn[q]; } }
    for (int q = 0; q < nc; q++) for (int t = 0; t < 2; t++) { int g = t * L + cand[q]; ld0[g] = nl[t][q]; D[g] = nD[t][q]; if (m->mix) XX[g] = nX[t][q]; }
    auto upd = [&](const double* w, double* f, int xa, int xb) { if (xa) for (int j = 0; j < L; j++) f[j] += xa * w[(size_t)a * L + j]; if (xb) for (int j = 0; j < L; j++) f[j] += xb * w[(size_t)b * L + j]; };
    upd(m->w, fq.data(), Q(na) - Q(s[a]), Q(nb_) - Q(s[b])); upd(m->u, fs.data(), Sz(na) - Sz(s[a]), Sz(nb_) - Sz(s[b])); upd(m->v, fp.data(), Pd(na) - Pd(s[a]), Pd(nb_) - Pd(s[b])); lj += dj; s[a] = na; s[b] = nb_; }
  void sweep(double pnn, double pany) { for (int q = 0; q < L; q++) { double c = r.uni(); int i = r.below(L), j, x, y;
      if (c < pnn + pany) { j = c < pnn ? m->nn[4 * i + r.below(4)] : (i + 1 + r.below(L - 1)) % L; x = s[j]; y = s[i]; if (x == y) continue; } else { j = m->nn[4 * i + r.below(4)]; int bit = 1 + r.below(2); if (!((s[i] ^ s[j]) & bit)) continue; x = s[i] ^ bit; y = s[j] ^ bit; }
      prop++; double v = prepare(i, j, x, y); if (r.uni() < v * v) { accept(); acc++; } } }
  double eloc() { double e = 0; for (int i = 0; i < L; i++) if (s[i] == 3) e += m->U; for (int i = 0; i < L; i++) for (int d = 0; d < 4; d++) { int j = m->nn[4 * i + d]; for (int bit = 1; bit <= 2; bit++) if ((s[i] & bit) && !(s[j] & bit)) e -= prepare(i, j, s[i] ^ bit, s[j] ^ bit); } return e; }
  double logpsi() const { return z[0].logdet + (ns > 1 ? z[1].logdet : 0.0) + lj; } int sign() const { return z[0].sg * (ns > 1 ? z[1].sg : 1); }
};
template <class R> int run_(const Pars* p, int nc, int8_t* conf, uint64_t* rng, int seeded, int burn, int ns, int thin, double pnn, double pany, int every, int8_t* oc, double* oe, double* ol, double* info) {
  Model m; *(Pars*)&m = *p; m.prep(); scipy_openblas_set_num_threads64_(1); int L = m.L, bad = 0; double worst = 0; long A = 0, P = 0;
  #pragma omp parallel reduction(+ : bad, A, P) reduction(max : worst)
  { Chain<R> c; c.init(&m);
    #pragma omp for schedule(dynamic, 1)
    for (int z = 0; z < nc; z++) { memcpy(c.s.data(), conf + (size_t)z * L, L); if (seeded) memcpy(c.r.s, rng + 4 * z, 32); else c.r.seed(rng[4 * z]); c.acc = c.prop = 0; if (!c.refresh()) { bad++; continue; }
      int t = 0; auto step = [&]() { c.sweep(pnn, pany); if (++t % every == 0) { double o = c.logpsi(); if (!c.refresh()) { bad++; return; } worst = std::max(worst, fabs(o - c.logpsi())); } };
      for (int b = 0; b < burn; b++) step();
      for (int q = 0; q < ns; q++) { for (int b = 0; b < thin; b++) step(); size_t o = (size_t)q * nc + z; if (oc) memcpy(oc + o * L, c.s.data(), L); if (oe) oe[o] = c.eloc(); if (ol) ol[o] = c.logpsi(); }
      memcpy(conf + (size_t)z * L, c.s.data(), L); memcpy(rng + 4 * z, c.r.s, 32); A += c.acc; P += c.prop; } }
  info[0] = P ? (double)A / P : 0; info[1] = worst; info[2] = bad; return bad; }
extern "C" {
int prun(int single, const Pars* p, int nc, int8_t* conf, uint64_t* rng, int seeded, int burn, int ns, int thin, double pnn, double pany, int every, int8_t* oc, double* oe, double* ol, double* info) {
  return single ? run_<float>(p, nc, conf, rng, seeded, burn, ns, thin, pnn, pany, every, oc, oe, ol, info) : run_<double>(p, nc, conf, rng, seeded, burn, ns, thin, pnn, pany, every, oc, oe, ol, info); }
// energies, log|psi|, sign and the parameter derivatives tied by class maps (class < 0: not a parameter):
//   cB (2,L,KB,2,4), cH0 (2,L,4), cH (2,L,K,4,4), cO (2,L,L) or with mix (2L,2L): Phi <- (1 + O) Phi, sO its signs, cT0 (L,4), cT (L,K,4,4), cE0, cE like cH0, cH with site signs sE (2,L), cJ (3,L,L): pair factors. O[n][nP].
int peval(const Pars* p, int n, const int8_t* conf, double* oe, double* ol, int* osg, int nP, const int* cB, const int* cH0, const int* cH, const int* cO, const float* sO, const int* cT0, const int* cT, const int* cE0, const int* cE, const float* sE, const int* cJ, const int* cC, const double* scale, float* O) {
  Model m; *(Pars*)&m = *p; m.prep(); scipy_openblas_set_num_threads64_(1); int L = m.L, bad = 0, K = m.K, KB = m.KB;
  #pragma omp parallel reduction(+ : bad)
  { Chain<double> c; c.init(&m); std::vector<double> G((size_t)L * L), g(nP + 1);
    #pragma omp for schedule(dynamic, 1)
    for (int z = 0; z < n; z++) { memcpy(c.s.data(), conf + (size_t)z * L, L); if (!c.refresh()) { bad++; if (ol) ol[z] = -INFINITY; if (osg) osg[z] = 0; if (oe) oe[z] = NAN; continue; }
      if (oe) oe[z] = c.eloc(); if (ol) ol[z] = c.logpsi(); if (osg) osg[z] = c.sign();
      if (O) { std::fill(g.begin(), g.end(), 0.0); double* o = g.data() + 1; const int8_t* s = c.s.data();
        for (int h = 0; h < c.ns; h++) { auto& q = c.z[h]; int N = q.N, Lc = q.L; G.resize((size_t)Lc * Lc); std::fill(G.begin(), G.end(), 0.0);        // G[a][b] = sum_k B[r_k, a] T[k][b]
          for (int k = 0; k < N; k++) { int t = q.at[k] / L, i = q.at[k] % L; const double* Tk = &q.T[(size_t)k * Lc]; const double* To = Tk + q.off[t]; for (int d = 0; d < KB; d++) { int a = m.nbB[i * KB + d]; o[cB[((t * L + i) * KB + d) * 8 + 4 * (s[i] == 3) + s[a]]] += c.D[t * L + a] * (m.mix ? To[a] + c.XX[t * L + a] * Tk[a + q.off[1 - t]] : To[a]); double x = m.bv(t, i, d, s[i] == 3, s[a]); if (x == 0) continue; double* y = &G[(size_t)(a + q.off[t]) * Lc];
              #pragma omp simd
              for (int b = 0; b < Lc; b++) y[b] += x * Tk[b]; } }
          for (int t = q.t0; t <= q.t1; t++) for (int a = 0; a < L; a++) { int g = a + q.off[t]; double Da = c.D[t * L + a]; double x = Da * G[(size_t)g * Lc + g]; if (m.mix) { double z2 = Da * G[(size_t)g * Lc + a + q.off[1 - t]]; x += c.XX[t * L + a] * z2; z2 *= sE[t * L + a]; o[cE0[(t * L + a) * 4 + s[a]]] += z2; const int* he = cE + (size_t)(t * L + a) * K * 16 + 4 * s[a]; for (int d = 0; d < K; d++) o[he[16 * d + s[m.nb[a * K + d]]]] += z2; } int si = s[a]; o[cH0[(t * L + a) * 4 + si]] += x; const int* hh = cH + (size_t)(t * L + a) * K * 16 + 4 * si; for (int d = 0; d < K; d++) o[hh[16 * d + s[m.nb[a * K + d]]]] += x;
            const int* co = cO + ((size_t)t * L + a) * Lc; const float* so = sO + ((size_t)t * L + a) * Lc; const double* y = &G[(size_t)g * Lc]; if (m.mix) { double E2 = c.D[(1 - t) * L + a] * c.XX[(1 - t) * L + a]; const double* y2 = &G[(size_t)(a + q.off[1 - t]) * Lc]; for (int b = 0; b < Lc; b++) o[co[b]] += so[b] * (Da * y[b] + E2 * y2[b]); } else for (int b = 0; b < Lc; b++) o[co[b]] += so[b] * Da * y[b]; } }
        for (int a = 0; a < L; a++) { o[cT0[4 * a + s[a]]] += 1; o[cC[c.ccode(a, s)]] += 1; const int* h = cT + (size_t)a * K * 16 + 4 * s[a]; for (int d = 0; d < K; d++) o[h[16 * d + s[m.nb[a * K + d]]]] += 1;
          double x[3] = {(double)Q(s[a]), (double)Sz(s[a]), (double)Pd(s[a])}; for (int f = 0; f < 3; f++) if (x[f] != 0) { const int* cj = cJ + ((size_t)f * L + a) * L; for (int b = 0; b < L; b++) { double y = f == 0 ? Q(s[b]) : f == 1 ? Sz(s[b]) : Pd(s[b]); o[cj[b]] += 0.5 * x[f] * y; } } }
        for (int k = 0; k < nP; k++) O[(size_t)z * nP + k] = (float)(o[k] * scale[k]); } } }
  return bad; }
void pthreads(int n) { scipy_openblas_set_num_threads64_(n); }
}
#include <memory>
struct Host { Pars p; Model m; std::vector<std::vector<double>> store; std::vector<std::unique_ptr<Chain<double>>> slot; std::vector<std::vector<int8_t>> last, older; std::vector<int> age, osg; std::vector<std::unique_ptr<Chain<double>>> loc; long full = 0, step = 0, near_ = 0; int refresh_every = 1000; };
static inline int differ(int L, const int8_t* a, const int8_t* b, int* at, int most) { int n = 0; int i = 0; for (; i + 8 <= L; i += 8) { uint64_t u, v; memcpy(&u, a + i, 8); memcpy(&v, b + i, 8); if (u != v) for (int j = i; j < i + 8; j++) if (a[j] != b[j]) { if (n < most) at[n] = j; if (++n > most) return n; } } for (; i < L; i++) if (a[i] != b[i]) { if (n < most) at[n] = i; if (++n > most) return n; } return n; }
static bool movable(int oa, int ob, int na, int nb) { return up(oa) + up(ob) == up(na) + up(nb) && dn(oa) + dn(ob) == dn(na) + dn(nb); }
struct Val { double l; int sg; };
static bool near_value(Chain<double>& c, const int8_t* y, Val& o) { int at[2]; int n = differ(c.L, c.s.data(), y, at, 2); if (n > 2 || n == 1) return false; if (n == 0) { o = {c.logpsi(), c.sign()}; return true; }
  if (!movable(c.s[at[0]], c.s[at[1]], y[at[0]], y[at[1]])) return false; double r = c.prepare(at[0], at[1], y[at[0]], y[at[1]]);
  // rows keep their place in prepare(); the sign convention orders electrons by site
  int sg = c.sign() * (r < 0 ? -1 : 1); double l = c.logpsi() + c.dj + log(fabs(c.z[0].det)) + (c.ns > 1 ? log(fabs(c.z[1].det)) : 0.0); o = {r == 0 ? -INFINITY : l, sg}; return true; }
static int ordersign(const Chain<double>& c) { int s = 1; for (int t = 0; t < c.ns; t++) { const auto& z = c.z[t]; static thread_local std::vector<int> q; q = z.at; int N = q.size(); static thread_local std::vector<char> seen; std::vector<int> rank(N); std::vector<std::pair<int, int>> v(N); for (int i = 0; i < N; i++) v[i] = {q[i], i}; std::sort(v.begin(), v.end()); for (int i = 0; i < N; i++) rank[v[i].second] = i; seen.assign(N, 0); for (int i = 0; i < N; i++) if (!seen[i]) { int l = 0, j = i; while (!seen[j]) { seen[j] = 1; j = rank[j]; l++; } if (!(l & 1)) s = -s; } } return s; }
// parity of the electrons between the two sites of a move, for every spin that moved
static int hopsign(const Chain<double>& c, const int8_t* y) { int at[2]; if (differ(c.L, c.s.data(), y, at, 2) != 2) return 1; int k = 0; for (int t = 0; t < 2; t++) if (((c.s[at[0]] ^ y[at[0]]) >> t) & 1) for (int i = at[0] + 1; i < at[1]; i++) k += (y[i] >> t) & 1; return k & 1 ? -1 : 1; }
extern "C" {
Host* host_new(const Pars* p) { Host* h = new Host; h->p = *p; int L = p->L; auto keep = [&](const double*& q, size_t n) { h->store.emplace_back(q, q + n); q = h->store.back().data(); }; h->store.reserve(20);
  if (p->mix) keep(h->p.Phi[0], (size_t)2 * L * (p->N[0] + p->N[1])); else { keep(h->p.Phi[0], (size_t)L * p->N[0]); keep(h->p.Phi[1], (size_t)L * p->N[1]); } keep(h->p.B, (size_t)2 * L * p->KB * 8); keep(h->p.h0, 8 * L); keep(h->p.h, (size_t)2 * L * p->K * 16); keep(h->p.w, (size_t)L * L); keep(h->p.u, (size_t)L * L); keep(h->p.v, (size_t)L * L); keep(h->p.t0, 4 * L); keep(h->p.t, (size_t)L * p->K * 16); keep(h->p.e0, 8 * L); keep(h->p.e, (size_t)2 * L * p->K * 16); keep(h->p.cn, 375);
  auto ki = [&](const int*& q, size_t n) { int* c = new int[n]; memcpy(c, q, 4 * n); q = c; }; ki(h->p.nn, 4 * L); ki(h->p.nb, (size_t)L * p->K); ki(h->p.nbB, (size_t)L * p->KB); *(Pars*)&h->m = h->p; h->m.prep(); return h; }
void host_stats(Host* h, long* o) { o[0] = h->full; o[1] = h->step; o[2] = h->near_; }
void host_logpsi(Host* h, int64_t n, const int8_t* x, double* out) {     // out (n, 2): log|psi|, phase
  scipy_openblas_set_num_threads64_(1); int L = h->m.L; std::vector<int8_t> S((size_t)n * L); int nt = omp_get_max_threads(); if ((int)h->loc.size() < nt) h->loc.resize(nt);
  const int NS = 512; if (h->slot.empty()) { h->slot.resize(NS); h->last.resize(NS); h->older.resize(NS); h->age.assign(NS, 0); h->osg.assign(NS, 1); }
  // rows that look like one Markov chain each: small batches; anything else goes by common parents
  bool chains = n <= NS; long full = 0, step = 0, nr = 0;
  #pragma omp parallel for schedule(static)
  for (int64_t r = 0; r < n; r++) for (int i = 0; i < L; i++) S[r * L + i] = (int8_t)(x[r * 2 * L + L + i] + 2 * x[r * 2 * L + i]);
  auto put = [&](int64_t r, Val v, int extra) { out[2 * r] = v.l; out[2 * r + 1] = v.sg * extra < 0 ? M_PI : 0.0; };
  auto fresh = [&](std::unique_ptr<Chain<double>>& c, const int8_t* y) { if (!c) { c.reset(new Chain<double>); c->init(&h->m); } memcpy(c->s.data(), y, L); return c->refresh(); };
  if (chains) {      // does the batch hold connected configurations of one parent instead?  rows 0..2 close to each other
    int at[4]; if (n > 2 && differ(L, &S[0], &S[L], at, 4) <= 4 && differ(L, &S[L], &S[2 * L], at, 4) <= 4) chains = false; }
  if (chains) {
    #pragma omp parallel for schedule(dynamic, 1) reduction(+ : full, step, nr)
    for (int64_t r = 0; r < n; r++) { auto& c = h->slot[r]; auto &la = h->last[r], &lb = h->older[r]; int w2[3]; auto keep = [&](const int8_t* q) { lb.swap(la); la.assign(q, q + L); }; const int8_t* y = &S[r * L]; Val v; bool ok = false;
      if (c) { ok = near_value(*c, y, v); if (ok) { nr++; if (memcmp(c->s.data(), y, L)) keep(y); }
        else for (int w = 0; w < 2 && !ok; w++) { auto& q = w ? lb : la;                       // the chain has moved to one of the last two configurations asked for
          if (q.empty() || differ(L, q.data(), y, w2, 2) > 2 || !memcmp(c->s.data(), q.data(), L) || !near_value(*c, q.data(), v)) continue;
          h->osg[r] *= hopsign(*c, q.data()); c->accept(); step++; if (++h->age[r] >= h->refresh_every) { c->refresh(); h->age[r] = 0; h->osg[r] = ordersign(*c); }
          la.clear(); lb.clear(); ok = near_value(*c, y, v); if (ok && memcmp(c->s.data(), y, L)) keep(y); } }
      if (!ok) { full++; bool good = fresh(c, y); h->age[r] = 0; la.clear(); lb.clear(); v = {good ? c->logpsi() : -INFINITY, good ? c->sign() : 1}; if (!good) { put(r, v, 1); c.reset(); la.clear(); continue; } h->osg[r] = ordersign(*c); }
      put(r, v, h->osg[r] * hopsign(*c, y)); } }
  else {
    #pragma omp parallel reduction(+ : full, nr)
    { auto& c = h->loc[omp_get_thread_num()]; bool have = false; int osg = 1; std::vector<int8_t> par(L);
      #pragma omp for schedule(dynamic, 1536)
      for (int64_t r = 0; r < n; r++) { const int8_t* y = &S[r * L]; Val v; if (have && near_value(*c, y, v)) { nr++; put(r, v, osg * hopsign(*c, y)); continue; }
        const int8_t* p = y; if (r + 2 < n) { const int8_t *a = y, *b = y + L, *d = y + 2 * L; for (int i = 0; i < L; i++) par[i] = a[i] == b[i] || a[i] == d[i] ? a[i] : b[i]; int at[2]; if (differ(L, par.data(), a, at, 2) <= 2 && differ(L, par.data(), b, at, 2) <= 2 && differ(L, par.data(), d, at, 2) <= 2) { int nu = 0, nd = 0; for (int i = 0; i < L; i++) { nu += up(par[i]); nd += dn(par[i]); } if (nu == h->m.N[0] && nd == h->m.N[1]) p = par.data(); } }
        full++; have = fresh(c, p); if (have) osg = ordersign(*c); if (!have || !near_value(*c, y, v)) { have = fresh(c, y); full++; if (!have) { put(r, {-INFINITY, 1}, 1); continue; } osg = ordersign(*c); v = {c->logpsi(), c->sign()}; } put(r, v, osg * hopsign(*c, y)); } } }
  h->full += full; h->step += step; h->near_ += nr; }
}
