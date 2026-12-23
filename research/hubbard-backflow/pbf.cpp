// VMC engine for propagator-backflow states:  psi(x) = sign * J(x) * det M_up(x) * det M_dn(x),
//   M_s[k][m] = sum_a B_s[r_k, a; c(r_k), x_a] D_s[a](x) Phi_s[a][m],   r_k the sites of the N_s electrons of spin s,
//   c = 1 when r_k is doubly occupied, x_a the state of the target site a ("gate"),
//   log D_s[a](x) = h0_s[a][x_a] + sum_d h_s[a][d][x_a][x_nb(a,d)]          (local field, any table)
//   log J = 1/2 (q w q + s u s + p v p) + sum_a t0[a][x_a] + sum_{a,d} t[a][d][x_a][x_nb(a,d)]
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
  int L, N[2], K, KB; double U; const int *nn, *nb, *nbB;      // hop neighbours (L,4), field neighbours (L,K), B slots (L,KB)
  const double *Phi[2], *B, *h0, *h, *w, *u, *v, *t0, *t;      // Phi (L,N), B (2,L,KB,2,4), h0 (2,L,4), h (2,L,K,4,4), t0 (L,4), t (L,K,4,4)
};
struct Model : Pars { std::vector<std::vector<std::pair<int, int>>> rnb, rB;   // rB[a]: (i, slot) with nbB[i][slot] = a
  bool gated;
  double bv(int t, int i, int d, int c, int xa) const { return B[(((size_t)t * L + i) * KB + d) * 8 + 4 * c + xa]; }
  void prep() { rnb.resize(L); rB.resize(L); for (int j = 0; j < L; j++) { for (int d = 0; d < K; d++) rnb[nb[j * K + d]].push_back({j, d}); for (int d = 0; d < KB; d++) rB[nbB[j * KB + d]].push_back({j, d}); }
    gated = false; for (size_t q = 0; q < (size_t)2 * L * KB && !gated; q++) for (int e = 1; e < 8; e++) if (B[8 * q + e] != B[8 * q]) { gated = true; break; } } };
template <class R> struct Side { int L, N; std::vector<R> T; std::vector<int> at, idx; std::vector<double> D, ld0; double logdet; int sg;
  int nA, A[RM]; double nl[RM], nD[RM]; int nr, rk[2], ro[2], rn[2], rc[2]; int r; double S[RM * RM], det; std::vector<R> U, V, X; bool touched;   // changed columns A; changed rows: index, old site, new site, new class
  int nk; int kn[RM * 8]; int cp[RM + 1]; int ci[RM * 30]; double cv[RM * 30]; double nrow[2][64]; };
template <class R> struct Chain {
  const Model* m; int L; std::vector<int8_t> s; Side<R> z[2]; std::vector<double> fq, fs, fp, M, Mi, W; std::vector<I> piv; std::vector<double> work; double lj; Rng r; long acc = 0, prop = 0; int a, b, na, nb_; double dj; std::vector<int> mark;
  void init(const Model* m_) { m = m_; L = m->L; s.assign(L, 0); fq.assign(L, 0); fs = fq; fp = fq; mark.assign(L, 0); for (int t = 0; t < 2; t++) { auto& c = z[t]; c.L = L; c.N = m->N[t]; c.T.assign((size_t)c.N * L, 0); c.at.assign(c.N, 0); c.idx.assign(L, -1); c.D.assign(L, 0); c.ld0 = c.D; c.U.assign((size_t)RM * L, 0); c.V.assign((size_t)RM * c.N, 0); c.X = c.V; } }
  double field(int t, int i, const int8_t* st) const { double x = m->h0[(t * L + i) * 4 + st[i]]; const double* h = m->h + (size_t)(t * L + i) * m->K * 16 + 4 * st[i]; for (int d = 0; d < m->K; d++) x += h[16 * d + st[m->nb[i * m->K + d]]]; return x; }
  double jlocal() const { double x = 0; for (int i = 0; i < L; i++) { x += m->t0[4 * i + s[i]]; const double* h = m->t + (size_t)i * m->K * 16 + 4 * s[i]; for (int d = 0; d < m->K; d++) x += h[16 * d + s[m->nb[i * m->K + d]]]; } return x; }
  bool refresh() {
    for (int t = 0; t < 2; t++) { auto& c = z[t]; int N = c.N, k = 0; std::fill(c.idx.begin(), c.idx.end(), -1); for (int i = 0; i < L; i++) if (s[i] >> t & 1) { if (k >= N) return false; c.at[k] = i; c.idx[i] = k++; } if (k != N) return false;
      for (int i = 0; i < L; i++) { c.ld0[i] = field(t, i, s.data()); c.D[i] = exp(c.ld0[i]); }
      M.resize((size_t)N * N); piv.resize(N); std::fill(M.begin(), M.end(), 0.0); const double* P = m->Phi[t];
      for (int q = 0; q < N; q++) for (int d = 0; d < m->KB; d++) { int j = m->nbB[c.at[q] * m->KB + d]; double x = m->bv(t, c.at[q], d, s[c.at[q]] == 3, s[j]) * c.D[j]; if (x == 0) continue; double* o = &M[(size_t)q * N]; const double* p = P + (size_t)j * N; for (int y = 0; y < N; y++) o[y] += x * p[y]; }
      I n = N, info; scipy_dgetrf_64_(&n, &n, M.data(), &n, piv.data(), &info); if (info) return false; c.logdet = 0; c.sg = 1; for (int i = 0; i < N; i++) { double d = M[(size_t)i * N + i]; c.logdet += log(fabs(d)); if (d < 0) c.sg = -c.sg; if (piv[i] != i + 1) c.sg = -c.sg; }
      if (work.size() < 64 * (size_t)N) work.resize(64 * (size_t)N); I lw = work.size(); scipy_dgetri_64_(&n, M.data(), &n, piv.data(), work.data(), &lw, &info); if (info) return false;
      W.resize((size_t)N * L); gemm(1, 1, N, L, N, 1.0, M.data(), N, P, N, 0.0, W.data(), L);      // M now holds Minv row major [m][k]; T[k][a] = sum_m Minv[m][k] Phi[a][m]
      for (size_t q = 0; q < (size_t)N * L; q++) c.T[q] = (R)W[q]; }
    lj = jlocal(); for (int i = 0; i < L; i++) { double x = 0, y = 0, q = 0; const double *w = m->w + (size_t)i * L, *u = m->u + (size_t)i * L, *v = m->v + (size_t)i * L; for (int j = 0; j < L; j++) { x += w[j] * Q(s[j]); y += u[j] * Sz(s[j]); q += v[j] * Pd(s[j]); } fq[i] = x; fs[i] = y; fp[i] = q; lj += 0.5 * (x * Q(s[i]) + y * Sz(s[i]) + q * Pd(s[i])); }
    return true; }
  double prepare(int a_, int b_, int na_, int nb2) {        // sites a, b take the states na, nb
    a = a_; b = b_; na = na_; nb_ = nb2; int oa = s[a], ob = s[b]; int8_t* st = s.data(); const int K = m->K; int cand[2 * RM], nc = 0; cand[nc++] = a; cand[nc++] = b;
    for (int e = 0; e < 2; e++) for (auto& x : m->rnb[e ? b : a]) { int j = x.first; bool seen = false; for (int c = 0; c < nc; c++) if (cand[c] == j) { seen = true; break; } if (!seen) { cand[nc++] = j; if (nc >= RM - 1) abort(); } }
    double dl = m->t0[4 * a + na] - m->t0[4 * a + oa] + m->t0[4 * b + nb2] - m->t0[4 * b + ob];
    double dh[2][2 * RM]; bool eq = oa == na && ob == nb2; (void)eq;
    for (int c = 0; c < nc; c++) { int j = cand[c]; const int* bn = &m->nb[j * K];
      if (c < 2) { double o = 0; const double* h = m->t + (size_t)j * K * 16 + 4 * st[j]; for (int d = 0; d < K; d++) o += h[16 * d + st[bn[d]]]; dl -= o; dh[0][c] = -z[0].ld0[j]; dh[1][c] = -z[1].ld0[j]; }
      else { dh[0][c] = dh[1][c] = 0; int o = st[j]; for (int d = 0; d < K; d++) { int e0, e1; if (bn[d] == a) { e0 = oa; e1 = na; } else if (bn[d] == b) { e0 = ob; e1 = nb2; } else continue; for (int t = 0; t < 2; t++) { const double* h = m->h + ((size_t)(t * L + j) * K + d) * 16 + 4 * o; dh[t][c] += h[e1] - h[e0]; } const double* h = m->t + ((size_t)j * K + d) * 16 + 4 * o; dl += h[e1] - h[e0]; } } }
    st[a] = na; st[b] = nb2;
    for (int c = 0; c < 2; c++) { int j = cand[c]; const int* bn = &m->nb[j * K]; const double* h = m->t + (size_t)j * K * 16 + 4 * st[j]; for (int d = 0; d < K; d++) dl += h[16 * d + st[bn[d]]]; dh[0][c] += field(0, j, st); dh[1][c] += field(1, j, st); }
    st[a] = oa; st[b] = ob;
    auto quad = [&](const double* w, const double* f, int xa, int xb) { return xa * f[a] + xb * f[b] + 0.5 * (xa * xa * w[(size_t)a * L + a] + xb * xb * w[(size_t)b * L + b]) + xa * xb * w[(size_t)a * L + b]; };
    dj = dl + quad(m->w, fq.data(), Q(na) - Q(oa), Q(nb2) - Q(ob)) + quad(m->u, fs.data(), Sz(na) - Sz(oa), Sz(nb2) - Sz(ob)) + quad(m->v, fp.data(), Pd(na) - Pd(oa), Pd(nb2) - Pd(ob));
    double rat = exp(dj);
    for (int t = 0; t < 2; t++) { auto& c = z[t]; int xa = oa >> t & 1, xb = ob >> t & 1, ya = na >> t & 1, yb = nb2 >> t & 1; c.nr = 0; auto addrow = [&](int o, int n, int cl) { int q = c.nr++; c.rk[q] = c.idx[o]; c.ro[q] = o; c.rn[q] = n; c.rc[q] = cl; };
      if (xa != ya) { if (xa == xb) { fprintf(stderr, "bad move\n"); abort(); } if (xa) addrow(a, b, nb2 == 3); else addrow(b, a, na == 3); }
      else if (m->gated) { if (xa && (oa == 3) != (na == 3)) addrow(a, a, na == 3); if (xb && (ob == 3) != (nb2 == 3)) addrow(b, b, nb2 == 3); } (void)yb;
      c.nA = 0; for (int q = 0; q < nc; q++) if (fabs(dh[t][q]) > 1e-14 || (q < 2 && m->gated && (q ? ob != nb2 : oa != na))) { int j = cand[q]; c.A[c.nA] = j; c.nl[c.nA] = c.ld0[j] + dh[t][q]; c.nD[c.nA] = exp(c.nl[c.nA]); c.nA++; }
      c.r = c.nA + c.nr; c.touched = c.r > 0; if (!c.r) { c.det = 1; continue; } rat *= small(t); if (rat == 0) return 0; }
    return rat; }
  int newstate(int j) const { return j == a ? na : j == b ? nb_ : s[j]; }
  // S = 1 + V Minv U with U = [changed columns outside the changed rows, unit vectors of the changed rows], V = [Phi_A ; (new row - old row) Phi]
  double small(int t) { auto& c = z[t]; int n = c.r, A = c.nA; const int KB = m->KB; static thread_local std::vector<int> pos; if ((int)pos.size() < c.N) pos.assign(c.N, -1); c.nk = 0; int nz = 0;
    for (int y = 0; y < A; y++) { c.cp[y] = nz; int j = c.A[y]; int x0 = s[j], x1 = newstate(j); double D0 = c.D[j], D1 = c.nD[y]; for (auto& e : m->rB[j]) { int i = e.first, k = c.idx[i]; if (k < 0 || (c.nr && k == c.rk[0]) || (c.nr > 1 && k == c.rk[1])) continue; int cl = s[i] == 3; const double* bb = m->B + (((size_t)t * L + i) * KB + e.second) * 8 + 4 * cl;
        double v = bb[x1] * D1 - bb[x0] * D0; if (v == 0) continue; if (pos[k] < 0) { pos[k] = c.nk; c.kn[c.nk++] = k; } c.ci[nz] = pos[k]; c.cv[nz++] = v; } } c.cp[A] = nz;
    for (int q = 0; q < c.nk; q++) pos[c.kn[q]] = -1;
    int nsite[2][64]; for (int q = 0; q < c.nr; q++) { int j = c.rn[q]; for (int d = 0; d < KB; d++) { int e = m->nbB[j * KB + d]; nsite[q][d] = e; double Dn = c.D[e]; c.nrow[q][d] = m->bv(t, j, d, c.rc[q], newstate(e)) * Dn; }
      for (int y = 0; y < A; y++) for (int d = 0; d < KB; d++) if (nsite[q][d] == c.A[y]) c.nrow[q][d] = m->bv(t, j, d, c.rc[q], newstate(c.A[y])) * c.nD[y]; }
    static thread_local std::vector<double> TT; if (TT.size() < (size_t)(RM * 8 + 2) * RM) TT.resize((size_t)(RM * 8 + 2) * RM); const int w = (n + 7) & ~7; double* tt = TT.data();
    auto fill = [&](int k, double* o) { const R* Tk = &c.T[(size_t)k * L]; for (int x = 0; x < A; x++) o[x] = Tk[c.A[x]]; for (int q = 0; q < c.nr; q++) { double v = 0; for (int d = 0; d < KB; d++) v += c.nrow[q][d] * Tk[nsite[q][d]]; o[A + q] = v; } };
    for (int q = 0; q < c.nk; q++) fill(c.kn[q], tt + (size_t)q * w);
    alignas(64) double S[RM * RM];                                    // S transposed: S[y][x], columns contiguous
    for (int y = 0; y < A; y++) { double* o = S + (size_t)y * w; for (int x = 0; x < w; x++) o[x] = 0; for (int l = c.cp[y]; l < c.cp[y + 1]; l++) { const double* p = tt + (size_t)c.ci[l] * w; double v = c.cv[l];
          #pragma omp simd
          for (int x = 0; x < w; x++) o[x] += v * p[x]; } o[y] += 1; }
    for (int q = 0; q < c.nr; q++) fill(c.rk[q], S + (size_t)(A + q) * w);
    for (int y = 0; y < n; y++) for (int x = 0; x < n; x++) c.S[x * n + y] = S[(size_t)y * w + x];
    double det = 1; for (int q = 0; q < n; q++) { int p = q; for (int x = q + 1; x < n; x++) if (fabs(S[x * w + q]) > fabs(S[p * w + q])) p = x; if (S[p * w + q] == 0) { det = 0; break; } if (p != q) { det = -det; for (int y = q; y < n; y++) std::swap(S[q * w + y], S[p * w + y]); } det *= S[q * w + q]; double id = 1 / S[q * w + q]; const double* sq = S + q * w;
        for (int x = q + 1; x < n; x++) { double* sx = S + x * w; double f = sx[q] * id; if (f != 0) {
            #pragma omp simd
            for (int y = q + 1; y < n; y++) sx[y] -= f * sq[y]; } } }
    c.det = det; return det; }
  void accept() {
    for (int t = 0; t < 2; t++) { auto& c = z[t]; if (!c.touched) continue; int n = c.r, A = c.nA, N = c.N; const int KB = m->KB; double S[RM * RM], Si[RM * RM]; memcpy(S, c.S, sizeof(double) * n * n); for (int x = 0; x < n * n; x++) Si[x] = 0; for (int x = 0; x < n; x++) Si[x * n + x] = 1;
      for (int q = 0; q < n; q++) { int p = q; for (int x = q + 1; x < n; x++) if (fabs(S[x * n + q]) > fabs(S[p * n + q])) p = x; if (p != q) for (int y = 0; y < n; y++) { std::swap(S[q * n + y], S[p * n + y]); std::swap(Si[q * n + y], Si[p * n + y]); } double id = 1 / S[q * n + q]; for (int y = 0; y < n; y++) { S[q * n + y] *= id; Si[q * n + y] *= id; } for (int x = 0; x < n; x++) if (x != q) { double f = S[x * n + q]; if (f != 0) for (int y = 0; y < n; y++) { S[x * n + y] -= f * S[q * n + y]; Si[x * n + y] -= f * Si[q * n + y]; } } }
      // U[y][a] = sum_k T[k][a] (changed column y)[k] ; V[x][k] = (V Minv)[x][k]
      for (int y = 0; y < A; y++) { R* o = &c.U[(size_t)y * L]; memset(o, 0, sizeof(R) * L); for (int l = c.cp[y]; l < c.cp[y + 1]; l++) { R x = (R)c.cv[l]; const R* Tk = &c.T[(size_t)c.kn[c.ci[l]] * L];
          #pragma omp simd
          for (int q = 0; q < L; q++) o[q] += x * Tk[q]; } }
      for (int q = 0; q < c.nr; q++) memcpy(&c.U[(size_t)(A + q) * L], &c.T[(size_t)c.rk[q] * L], sizeof(R) * L);
      for (int k = 0; k < N; k++) { const R* Tk = &c.T[(size_t)k * L]; for (int x = 0; x < A; x++) c.V[(size_t)x * N + k] = Tk[c.A[x]]; for (int q = 0; q < c.nr; q++) { double v = 0; const int* ns = &m->nbB[c.rn[q] * KB]; for (int d = 0; d < KB; d++) v += c.nrow[q][d] * Tk[ns[d]]; c.V[(size_t)(A + q) * N + k] = (R)(v - (k == c.rk[q])); } }
      R Sr[RM * RM]; for (int x = 0; x < n * n; x++) Sr[x] = (R)Si[x]; gemm(0, 0, n, N, n, (R)1, Sr, n, c.V.data(), N, (R)0, c.X.data(), N); gemm(1, 0, N, L, n, (R)-1, c.X.data(), N, c.U.data(), L, (R)1, c.T.data(), L);
      c.logdet += log(fabs(c.det)); if (c.det < 0) c.sg = -c.sg; for (int x = 0; x < A; x++) { c.ld0[c.A[x]] = c.nl[x]; c.D[c.A[x]] = c.nD[x]; } for (int q = 0; q < c.nr; q++) if (c.ro[q] != c.rn[q]) { c.idx[c.ro[q]] = -1; c.idx[c.rn[q]] = c.rk[q]; c.at[c.rk[q]] = c.rn[q]; } }
    auto upd = [&](const double* w, double* f, int xa, int xb) { if (xa) for (int j = 0; j < L; j++) f[j] += xa * w[(size_t)a * L + j]; if (xb) for (int j = 0; j < L; j++) f[j] += xb * w[(size_t)b * L + j]; };
    upd(m->w, fq.data(), Q(na) - Q(s[a]), Q(nb_) - Q(s[b])); upd(m->u, fs.data(), Sz(na) - Sz(s[a]), Sz(nb_) - Sz(s[b])); upd(m->v, fp.data(), Pd(na) - Pd(s[a]), Pd(nb_) - Pd(s[b])); lj += dj; s[a] = na; s[b] = nb_; }
  void sweep(double pnn, double pany) { for (int q = 0; q < L; q++) { double c = r.uni(); int i = r.below(L), j, x, y;
      if (c < pnn + pany) { j = c < pnn ? m->nn[4 * i + r.below(4)] : (i + 1 + r.below(L - 1)) % L; x = s[j]; y = s[i]; if (x == y) continue; } else { j = m->nn[4 * i + r.below(4)]; int bit = 1 + r.below(2); if (!((s[i] ^ s[j]) & bit)) continue; x = s[i] ^ bit; y = s[j] ^ bit; }
      prop++; double v = prepare(i, j, x, y); if (r.uni() < v * v) { accept(); acc++; } } }
  double eloc() { double e = 0; for (int i = 0; i < L; i++) if (s[i] == 3) e += m->U; for (int i = 0; i < L; i++) for (int d = 0; d < 4; d++) { int j = m->nn[4 * i + d]; for (int bit = 1; bit <= 2; bit++) if ((s[i] & bit) && !(s[j] & bit)) e -= prepare(i, j, s[i] ^ bit, s[j] ^ bit); } return e; }
  double logpsi() const { return z[0].logdet + z[1].logdet + lj; } int sign() const { return z[0].sg * z[1].sg; }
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
//   cB (2,L,KB,2,4), cH0 (2,L,4), cH (2,L,K,4,4), cO (2,L,L): Phi <- (1 + O) Phi, cT0 (L,4), cT (L,K,4,4), cJ (3,L,L): pair factors. O[n][nP].
int peval(const Pars* p, int n, const int8_t* conf, double* oe, double* ol, int* osg, int nP, const int* cB, const int* cH0, const int* cH, const int* cO, const int* cT0, const int* cT, const int* cJ, const double* scale, float* O) {
  Model m; *(Pars*)&m = *p; m.prep(); scipy_openblas_set_num_threads64_(1); int L = m.L, bad = 0, K = m.K, KB = m.KB;
  #pragma omp parallel reduction(+ : bad)
  { Chain<double> c; c.init(&m); std::vector<double> G((size_t)L * L), g(nP + 1);
    #pragma omp for schedule(dynamic, 1)
    for (int z = 0; z < n; z++) { memcpy(c.s.data(), conf + (size_t)z * L, L); if (!c.refresh()) { bad++; if (ol) ol[z] = -INFINITY; if (osg) osg[z] = 0; if (oe) oe[z] = NAN; continue; }
      if (oe) oe[z] = c.eloc(); if (ol) ol[z] = c.logpsi(); if (osg) osg[z] = c.sign();
      if (O) { std::fill(g.begin(), g.end(), 0.0); double* o = g.data() + 1; const int8_t* s = c.s.data();
        for (int t = 0; t < 2; t++) { auto& q = c.z[t]; int N = q.N; std::fill(G.begin(), G.end(), 0.0);        // G[a][b] = sum_k B[r_k, a] T[k][b]
          for (int k = 0; k < N; k++) { int i = q.at[k]; const double* Tk = &q.T[(size_t)k * L]; for (int d = 0; d < KB; d++) { int a = m.nbB[i * KB + d]; o[cB[((t * L + i) * KB + d) * 8 + 4 * (s[i] == 3) + s[a]]] += q.D[a] * Tk[a]; double x = m.bv(t, i, d, s[i] == 3, s[a]); if (x == 0) continue; double* y = &G[(size_t)a * L];
              #pragma omp simd
              for (int b = 0; b < L; b++) y[b] += x * Tk[b]; } }
          for (int a = 0; a < L; a++) { double x = q.D[a] * G[(size_t)a * L + a]; int si = s[a]; o[cH0[(t * L + a) * 4 + si]] += x; const int* h = cH + (size_t)(t * L + a) * K * 16 + 4 * si; for (int d = 0; d < K; d++) o[h[16 * d + s[m.nb[a * K + d]]]] += x;
            const int* co = cO + ((size_t)t * L + a) * L; const double* y = &G[(size_t)a * L]; double Da = q.D[a]; for (int b = 0; b < L; b++) o[co[b]] += Da * y[b]; } }
        for (int a = 0; a < L; a++) { o[cT0[4 * a + s[a]]] += 1; const int* h = cT + (size_t)a * K * 16 + 4 * s[a]; for (int d = 0; d < K; d++) o[h[16 * d + s[m.nb[a * K + d]]]] += 1;
          double x[3] = {(double)Q(s[a]), (double)Sz(s[a]), (double)Pd(s[a])}; for (int f = 0; f < 3; f++) if (x[f] != 0) { const int* cj = cJ + ((size_t)f * L + a) * L; for (int b = 0; b < L; b++) { double y = f == 0 ? Q(s[b]) : f == 1 ? Sz(s[b]) : Pd(s[b]); o[cj[b]] += 0.5 * x[f] * y; } } }
        for (int k = 0; k < nP; k++) O[(size_t)z * nP + k] = (float)(o[k] * scale[k]); } } }
  return bad; }
void pthreads(int n) { scipy_openblas_set_num_threads64_(n); }
}
