// VMC engine for a conditioned fermion circuit:  psi(x) = sign * J(x) * det M(x),  M[k] = sum_j B[x](r_k, j) sum_b E[x](j, b) Phi[b],
//   spin orbitals c = spin * L + site; r_k those filled in x; Phi (2L, N) mixes the spins (moments in the plane).
// Local environment of site i seen by spin up: star(i) = x_i + 4 x_{+y} + 16 x_{-y} + 64 x_{+x} + 256 x_{-x}; spin down sees the same with up and down exchanged.
//   E(j, j)          = D_j = exp f0[star(j)]                      field gate, any function of the site and its four neighbours
//   E(j, other spin) = D_j prof[site] fm[star(j)]                 spin-mixing gate: a moment that depends on the environment
//   E(j, j + d)      = D_j hop[d][x_j][x_{j+d}]                   conditioned inner hopping
//   B(r, j)          = b[slot] + kap[slot][paired(r)][x_j]        outer hopping, resolved by the interaction energy at both ends (slots 0..4: r and its neighbours)
//   log J = 1/2 (q w q + s u s + p v p) + sum_i ja[star(i)]
// Kept: T[c][k] = (Phi M^-1)[c][k] and TE = E T. One move is a determinant of size (changed rows of E) + (changed columns of B) + (changed rows).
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
struct Rng {
  uint64_t s[4];
  static uint64_t rotl(uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
  uint64_t next() { uint64_t a = rotl(s[1] * 5, 7) * 9, t = s[1] << 17; s[2] ^= s[0]; s[3] ^= s[1]; s[1] ^= s[2]; s[0] ^= s[3]; s[2] ^= t; s[3] = rotl(s[3], 45); return a; }
  double uni() { return (next() >> 11) * 0x1.0p-53; }
  int below(int n) { return (int)(((__uint128_t)next() * (uint64_t)n) >> 64); }
};
static inline int Q(int s) { return (s & 1) + (s >> 1) - 1; }
static inline int Sz(int s) { return (s & 1) - (s >> 1); }
static inline int Pd(int s) { return s == 0 || s == 3; }
static const int RM = 64;

struct Pars {
  int L, N, KB; double U; const int *nn, *nbB;               // (L,4) order +y -y +x -x; (L,KB), slot 0 = the site, 1..4 = its neighbours
  const double *Phi, *b, *f0, *fm, *hop, *kap, *ja, *prof, *w, *u, *v;   // (2L,N) (KB) (1024) (1024) (4,4,4) (5,2,4) (1024) (L) (L,L) x 3
};
static const int SW[4] = {0, 2, 1, 3}, ES = 6, PW[5] = {1, 4, 16, 64, 256};
struct Model : Pars {
  std::vector<std::vector<std::pair<int, int>>> rB; std::vector<int> tg; std::vector<double> ef; bool hask;   // rB[j]: (r, slot) with nbB[r][slot] = j; tg[c][6]: targets of a row of E
  void prep() {
    ef.resize(1024); for (int q = 0; q < 1024; q++) ef[q] = exp(f0[q]);
    rB.resize(L); for (int j = 0; j < L; j++) for (int d = 0; d < KB; d++) rB[nbB[j * KB + d]].push_back({j, d});
    tg.resize((size_t)2 * L * ES); for (int c = 0; c < 2 * L; c++) { int i = c % L, o = c - i; tg[c * ES] = c; tg[c * ES + 1] = L - o + i; for (int d = 0; d < 4; d++) tg[c * ES + 2 + d] = o + nn[4 * i + d]; }
    hask = false; for (int q = 0; q < 40; q++) if (kap[q] != 0) hask = true;
  }
};

struct Feat { int nf, nt, T; const int *src, *term, *touch, *touchn; const float* W; const double* lam; const double* stag; };
static inline double Aval(int content, int st, double stag) { double q = Q(st); return content==0?q:content==1?Sz(st):content==2?stag*Sz(st):content==3?q*q:1.0; }
static inline double Bval(int b, int st) { double q = Q(st); return b==0?1.0:b==1?q:b==2?q*q:Sz(st); }
template <class R> struct Chain {
  const Model* m; int L, N, C, KB; std::vector<int8_t> s; std::vector<R> T, TE, Tr, TEr, gu, VM, X_, Ud, G, GE; std::vector<int> at, idx, code[2]; std::vector<double> E, fq, fs, fp, M, W, work; std::vector<I> piv;
  double lj, logdet; int sg; bool cached = false; Rng r; long acc = 0, prop = 0;
  std::vector<int> slot, pos; std::vector<double> Zk; int nk, kl[512], un[RM]; std::pair<int, double> ul[RM][130];
  const Feat* ft = nullptr; std::vector<double> V; double Fval = 0; std::vector<int> touched; std::vector<double> Vn, Qc, Qn; std::vector<int> seen; int seenTok = 0;
  int a, b, na, nb_; double dj; int nA, A[24], ncode[24]; double nE[24][ES], dE[24][ES]; int nC, Cc[4]; int nR, Rk[4], Rn[4]; bool mv[4]; double rowB[4][128], S[RM * RM], det;
  void init(const Model* m_) {
    m = m_; L = m->L; N = m->N; C = 2 * L; KB = m->KB; s.assign(L, 0); T.assign((size_t)N * C, 0); TE = T; gu.assign((size_t)RM * C, 0); VM.assign((size_t)RM * N, 0); X_ = VM; Ud = VM; at.assign(N, 0); idx.assign(C, -1);
    slot.assign((size_t)L * L, -1); for (int i = 0; i < L; i++) for (int d = 0; d < KB; d++) slot[(size_t)i * L + m->nbB[i * KB + d]] = d; pos.assign(N, -1); Zk.assign((size_t)std::max(N, 1) * RM, 0); if (KB > 128 || N > 512) abort();
    code[0].assign(L, 0); code[1] = code[0]; E.assign((size_t)C * ES, 0); fq.assign(L, 0); fs = fq; fp = fq;
  }
  static int st(int x, int t) { return t ? SW[x] : x; }       // state of a site as seen by spin t
  int star(int i, int t) const { int v = st(s[i], t); for (int d = 0; d < 4; d++) v += PW[d + 1] * st(s[m->nn[4 * i + d]], t); return v; }
  void erow(int c, int cd, double* e) const {                 // row c of E for the environment cd
    double D = m->ef[cd]; e[0] = D; e[1] = D * m->prof[c % L] * m->fm[cd]; int x = cd & 3; for (int d = 0; d < 4; d++) e[2 + d] = D * m->hop[(d * 4 + x) * 4 + (cd / PW[d + 1] & 3)];
  }
  double bel(int slot, int paired, int xj) const { return m->b[slot] + (slot < 5 ? m->kap[(slot * 2 + paired) * 4 + xj] : 0.0); }
  bool refresh() {
    cached = false; int k = 0; std::fill(idx.begin(), idx.end(), -1);
    for (int c = 0; c < C; c++) if (s[c % L] >> (c / L) & 1) { if (k >= N) return false; at[k] = c; idx[c] = k++; }
    if (k != N) return false;
    lj = 0; for (int t = 0; t < 2; t++) for (int i = 0; i < L; i++) { code[t][i] = star(i, t); erow(t * L + i, code[t][i], &E[(size_t)(t * L + i) * ES]); if (!t) lj += m->ja[code[0][i]]; }
    W.assign((size_t)C * N, 0);                               // E Phi
    for (int c = 0; c < C; c++) for (int e = 0; e < ES; e++) { double x = E[(size_t)c * ES + e]; if (x == 0) continue; const double* p = m->Phi + (size_t)m->tg[c * ES + e] * N; double* o = &W[(size_t)c * N]; for (int z = 0; z < N; z++) o[z] += x * p[z]; }
    M.assign((size_t)N * N, 0); piv.resize(N);
    for (int q = 0; q < N; q++) { int c = at[q], t = c / L, i = c - t * L, pr = s[i] == 3; for (int d = 0; d < KB; d++) { int j = m->nbB[i * KB + d]; double x = bel(d, pr, st(s[j], t)); if (x == 0) continue; double* y = &M[(size_t)q * N]; const double* p = &W[(size_t)(t * L + j) * N]; for (int z = 0; z < N; z++) y[z] += x * p[z]; } }
    I n = N, info; scipy_dgetrf_64_(&n, &n, M.data(), &n, piv.data(), &info); if (info) return false;
    logdet = 0; sg = 1; for (int i = 0; i < N; i++) { double d = M[(size_t)i * N + i]; logdet += log(fabs(d)); if (d < 0) sg = -sg; if (piv[i] != i + 1) sg = -sg; }
    if (work.size() < 64 * (size_t)N) work.resize(64 * (size_t)N);
    I lw = work.size(); scipy_dgetri_64_(&n, M.data(), &n, piv.data(), work.data(), &lw, &info); if (info) return false;
    std::vector<double>& Z = W2; Z.resize((size_t)N * C); gemm(0, 0, C, N, N, 1.0, m->Phi, N, M.data(), N, 0.0, Z.data(), N); for (size_t q = 0; q < Z.size(); q++) T[q] = (R)Z[q];
    gemm(0, 0, C, N, N, 1.0, W.data(), N, M.data(), N, 0.0, Z.data(), N); for (size_t q = 0; q < Z.size(); q++) TE[q] = (R)Z[q];
    for (int i = 0; i < L; i++) {
      double x = 0, y = 0, p = 0; const double *w = m->w + (size_t)i * L, *u = m->u + (size_t)i * L, *v = m->v + (size_t)i * L;
      for (int j = 0; j < L; j++) { x += w[j] * Q(s[j]); y += u[j] * Sz(s[j]); p += v[j] * Pd(s[j]); }
      fq[i] = x; fs[i] = y; fp[i] = p; lj += 0.5 * (x * Q(s[i]) + y * Sz(s[i]) + p * Pd(s[i]));
    }
    return true;
  }
  std::vector<double> W2;
  void addrow(R* g, R* ge, double x, int k) const { const R *t = &Tr[(size_t)k * C], *e = &TEr[(size_t)k * C]; const R f = (R)x;
    #pragma omp simd
    for (int q = 0; q < C; q++) g[q] += f * t[q];
    #pragma omp simd
    for (int q = 0; q < C; q++) ge[q] += f * e[q]; }
  void cache() {                                              // G[y] = sum_k B(r_k, y) T[k], GE likewise with TE; valid until the next accept
    G.assign((size_t)C * C, 0); GE = G; Tr.resize(T.size()); TEr.resize(T.size()); for (int c = 0; c < C; c++) for (int k = 0; k < N; k++) { Tr[(size_t)k * C + c] = T[(size_t)c * N + k]; TEr[(size_t)k * C + c] = TE[(size_t)c * N + k]; }
    for (int k = 0; k < N; k++) { int c = at[k], t = c / L, i = c - t * L, pr = s[i] == 3; for (int d = 0; d < KB; d++) { int j = m->nbB[i * KB + d]; double x = bel(d, pr, st(s[j], t)); if (x != 0) addrow(&G[(size_t)(t * L + j) * C], &GE[(size_t)(t * L + j) * C], x, k); } }
    cached = true;
  }
  double prepare(int a_, int b_, int na_, int nb2) {          // sites a, b take the states na, nb; returns psi'/psi
    a = a_; b = b_; na = na_; nb_ = nb2; const int oa = s[a], ob = s[b];
    auto quad = [&](const double* w, const double* f, int xa, int xb) { return xa * f[a] + xb * f[b] + 0.5 * (xa * xa * w[(size_t)a * L + a] + xb * xb * w[(size_t)b * L + b]) + xa * xb * w[(size_t)a * L + b]; };
    dj = quad(m->w, fq.data(), Q(na) - Q(oa), Q(nb2) - Q(ob)) + quad(m->u, fs.data(), Sz(na) - Sz(oa), Sz(nb2) - Sz(ob)) + quad(m->v, fp.data(), Pd(na) - Pd(oa), Pd(nb2) - Pd(ob));
    // rows of E that change
    int sites[10], ns = 0; auto add = [&](int i) { for (int q = 0; q < ns; q++) if (sites[q] == i) return; sites[ns++] = i; };
    add(a); add(b); for (int d = 0; d < 4; d++) { add(m->nn[4 * a + d]); add(m->nn[4 * b + d]); }
    s[a] = na; s[b] = nb2; nA = 0;
    for (int q = 0; q < ns; q++) for (int t = 0; t < 2; t++) {
      int i = sites[q], c = t * L + i, cd = star(i, t); if (!t) dj += m->ja[cd] - m->ja[code[0][i]]; const double* o = &E[(size_t)c * ES]; bool ch = false; erow(c, cd, nE[nA]);
      for (int e = 0; e < ES; e++) { dE[nA][e] = nE[nA][e] - o[e]; if (fabs(dE[nA][e]) > 1e-14) ch = true; }
      if (ch) { A[nA] = c; ncode[nA++] = cd; }
    }
    // rows of M that move, or stay and become paired / unpaired
    nR = 0; for (int t = 0; t < 2; t++) {
      bool a0 = oa >> t & 1, a1 = na >> t & 1, b0 = ob >> t & 1, b1 = nb2 >> t & 1;
      if (a0 != a1) { Rk[nR] = idx[t * L + (a0 ? a : b)]; Rn[nR] = t * L + (a0 ? b : a); mv[nR++] = true; }
      else if (m->hask) { if (a0 && a1) { Rk[nR] = idx[t * L + a]; Rn[nR] = t * L + a; mv[nR++] = false; } if (b0 && b1) { Rk[nR] = idx[t * L + b]; Rn[nR] = t * L + b; mv[nR++] = false; } }
    }
    for (int q = 0; q < nR; q++) { int t = Rn[q] / L, i = Rn[q] - t * L, pr = s[i] == 3, pold = (i == a ? oa : ob) == 3; int nd = mv[q] ? KB : 5; for (int d = 0; d < nd; d++) { int j = m->nbB[i * KB + d]; rowB[q][d] = bel(d, pr, st(s[j], t)); if (!mv[q]) rowB[q][d] -= bel(d, pold, st(j == a ? oa : j == b ? ob : s[j], t)); } }
    nC = 0; if (m->hask) for (int t = 0; t < 2; t++) { Cc[nC++] = t * L + a; Cc[nC++] = t * L + b; }
    // S = 1 + (V M^-1) U. U is sparse in the rows: column z is the list ul[z] of (row, value); with G cached only the difference to the present B is listed.
    const int n = nA + nC + nR; double Ur[4][RM]; nk = 0;     // Ur[q][z]: entry of column z in the changed row q
    auto isR = [&](int k) { for (int q = 0; q < nR; q++) if (Rk[q] == k) return true; return false; };
    auto put = [&](int z, int k, double x) { if (pos[k] < 0) { pos[k] = nk; kl[nk++] = k; } ul[z][un[z]].first = pos[k]; ul[z][un[z]++].second = x; };
    auto colB = [&](int c, int z) {                           // change of the columns c (site a or b) of B on the rows that stay as they are
      int t = c / L, j = c - t * L, o = st(j == a ? oa : ob, t), w = st(s[j], t); for (int d = 0; d < 4; d++) { int i = m->nn[4 * j + d], k = idx[t * L + i]; if (i == a || i == b || k < 0) continue;
        int sl = 1; while (m->nbB[i * KB + sl] != j) sl++; int pr = s[i] == 3; double x = m->kap[(sl * 2 + pr) * 4 + w] - m->kap[(sl * 2 + pr) * 4 + o]; if (x != 0) put(z, k, x); } };
    for (int y = 0; y < nA; y++) {                            // columns B'(r', A_y)
      int c = A[y], t = c / L, j = c - t * L, xj = st(s[j], t); un[y] = 0; for (int q = 0; q < nR; q++) Ur[q][y] = 0;
      for (int q = 0; q < nR; q++) if (Rn[q] / L == t) { int i = Rn[q] % L, d = slot[(size_t)i * L + j]; if (d >= 0) Ur[q][y] = bel(d, s[i] == 3, xj); }
      if (cached) {
        if (m->hask && (j == a || j == b)) colB(c, y);
        for (int q = 0; q < nR; q++) { double x = Ur[q][y]; int cr = at[Rk[q]], i = cr % L, d = cr / L == t ? slot[(size_t)i * L + j] : -1; if (d >= 0) x -= bel(d, (i == a ? oa : ob) == 3, st(j == a ? oa : j == b ? ob : s[j], t)); if (x != 0) put(y, Rk[q], x); }
      } else {
        for (int q = 0; q < nR; q++) if (Ur[q][y] != 0) put(y, Rk[q], Ur[q][y]);
        for (auto& e : m->rB[j]) { int i = e.first, k = idx[t * L + i]; if (k < 0 || isR(k)) continue; double x = bel(e.second, s[i] == 3, xj); if (x != 0) put(y, k, x); }
      }
    }
    for (int y = 0; y < nC; y++) { int z = nA + y; un[z] = 0; colB(Cc[y], z); for (int q = 0; q < nR; q++) Ur[q][z] = 0; }
    for (int y = 0; y < nR; y++) { int z = nA + nC + y; un[z] = 0; put(z, Rk[y], 1.0); for (int q = 0; q < nR; q++) Ur[q][z] = q == y; }
    if (cached) for (int q = 0; q < nk; q++) functional(&Tr[(size_t)kl[q] * C], &TEr[(size_t)kl[q] * C], &Zk[(size_t)q * RM]);
    else {                                                    // V M^-1 on all rows at once
      auto lin = [&](R* o, double x, const R* t) { const R f = (R)x;
        #pragma omp simd
        for (int k = 0; k < N; k++) o[k] += f * t[k]; };
      memset(VM.data(), 0, sizeof(R) * n * N);
      for (int q = 0; q < nA; q++) for (int e = 0; e < ES; e++) if (dE[q][e] != 0) lin(&VM[(size_t)q * N], dE[q][e], &T[(size_t)m->tg[A[q] * ES + e] * N]);
      for (int q = 0; q < nC; q++) lin(&VM[(size_t)(nA + q) * N], 1.0, &TE[(size_t)Cc[q] * N]);
      for (int q = 0; q < nR; q++) { int o = Rn[q] / L * L, nd = mv[q] ? KB : 5; const int* t = m->nbB + (size_t)(Rn[q] - o) * KB; for (int d = 0; d < nd; d++) if (rowB[q][d] != 0) lin(&VM[(size_t)(nA + nC + q) * N], rowB[q][d], &TE[(size_t)(o + t[d]) * N]); }
      for (int v = 0; v < n; v++) { const R* o = &VM[(size_t)v * N]; for (int q = 0; q < nk; q++) Zk[(size_t)q * RM + v] = o[kl[q]]; }
    }
    for (int q = 0; q < nk; q++) pos[kl[q]] = -1;
    double St[RM * RM];                                       // transposed: St[z][v]
    for (int z = 0; z < n; z++) {
      double* o = St + z * n; if (cached && z < nA) functional(&G[(size_t)A[z] * C], &GE[(size_t)A[z] * C], o); else for (int v = 0; v < n; v++) o[v] = 0;
      for (int l = 0; l < un[z]; l++) { const double *zk = &Zk[(size_t)ul[z][l].first * RM], x = ul[z][l].second;
        #pragma omp simd
        for (int v = 0; v < n; v++) o[v] += x * zk[v]; }
      for (int q = 0; q < nR; q++) if (mv[q]) o[nA + nC + q] -= Ur[q][z];
      o[z] += 1;
    }
    for (int x = 0; x < n; x++) for (int y = 0; y < n; y++) S[x * n + y] = St[y * n + x];
    s[a] = oa; s[b] = ob;
    double Z[RM * RM]; memcpy(Z, S, sizeof(double) * n * n); det = 1;
    for (int q = 0; q < n; q++) {
      int p = q; for (int x = q + 1; x < n; x++) if (fabs(Z[x * n + q]) > fabs(Z[p * n + q])) p = x;
      if (Z[p * n + q] == 0) { det = 0; break; }
      if (p != q) { det = -det; for (int y = q; y < n; y++) std::swap(Z[q * n + y], Z[p * n + y]); }
      det *= Z[q * n + q]; double id = 1 / Z[q * n + q];
      for (int x = q + 1; x < n; x++) { double f = Z[x * n + q] * id; if (f != 0) for (int y = q + 1; y < n; y++) Z[x * n + y] -= f * Z[q * n + y]; }
    }
    return det * exp(dj);
  }
  void functional(const R* t, const R* e, double* o) const {  // V applied to one row of T and TE (without the -1 of a moved row)
    for (int q = 0; q < nA; q++) { const int* g = &m->tg[A[q] * ES]; double v = 0; for (int z = 0; z < ES; z++) v += dE[q][z] * t[g[z]]; o[q] = v; }
    for (int q = 0; q < nC; q++) o[nA + q] = e[Cc[q]];
    for (int q = 0; q < nR; q++) o[nA + nC + q] = rowof(q, e);
  }
  double rowof(int q, const R* e) const { int o = Rn[q] / L * L; const int* t = m->nbB + (size_t)(Rn[q] - o) * KB; double v = 0; int nd = mv[q] ? KB : 5; for (int d = 0; d < nd; d++) v += rowB[q][d] * e[o + t[d]]; return v; }
  void accept() {
    cached = false; const int n = nA + nC + nR; double Z[RM * RM], Si[RM * RM] = {0}; memcpy(Z, S, sizeof(double) * n * n); for (int x = 0; x < n; x++) Si[x * n + x] = 1;
    for (int q = 0; q < n; q++) {
      int p = q; for (int x = q + 1; x < n; x++) if (fabs(Z[x * n + q]) > fabs(Z[p * n + q])) p = x;
      if (p != q) for (int y = 0; y < n; y++) { std::swap(Z[q * n + y], Z[p * n + y]); std::swap(Si[q * n + y], Si[p * n + y]); }
      double id = 1 / Z[q * n + q]; for (int y = 0; y < n; y++) { Z[q * n + y] *= id; Si[q * n + y] *= id; }
      for (int x = 0; x < n; x++) if (x != q) { double f = Z[x * n + q]; if (f != 0) for (int y = 0; y < n; y++) { Z[x * n + y] -= f * Z[q * n + y]; Si[x * n + y] -= f * Si[q * n + y]; } }
    }
    for (int q = 0; q < nR; q++) if (mv[q]) VM[(size_t)(nA + nC + q) * N + Rk[q]] -= 1;
    std::fill(Ud.begin(), Ud.begin() + (size_t)n * N, (R)0); for (int z = 0; z < n; z++) for (int l = 0; l < un[z]; l++) Ud[(size_t)z * N + kl[ul[z][l].first]] += (R)ul[z][l].second;
    R Sr[RM * RM]; for (int x = 0; x < n * n; x++) Sr[x] = (R)Si[x];
    gemm(0, 1, C, n, N, (R)1, T.data(), N, Ud.data(), N, (R)0, gu.data(), n);                                       // T U
    gemm(0, 0, n, N, n, (R)1, Sr, n, VM.data(), N, (R)0, X_.data(), N); gemm(0, 0, C, N, n, (R)-1, gu.data(), n, X_.data(), N, (R)1, T.data(), N);
    for (int q = 0; q < nA; q++) { memcpy(&E[(size_t)A[q] * ES], nE[q], sizeof(nE[q])); }
    for (int c = 0; c < C; c++) { R* o = &TE[(size_t)c * N]; memset(o, 0, sizeof(R) * N); for (int e = 0; e < ES; e++) { const R f = (R)E[(size_t)c * ES + e]; if (f == 0) continue; const R* t = &T[(size_t)m->tg[c * ES + e] * N];
      #pragma omp simd
      for (int k = 0; k < N; k++) o[k] += f * t[k]; } }
    logdet += log(fabs(det)); if (det < 0) sg = -sg;
    for (int q = 0; q < nR; q++) if (mv[q]) idx[at[Rk[q]]] = -1;
    for (int q = 0; q < nR; q++) if (mv[q]) { idx[Rn[q]] = Rk[q]; at[Rk[q]] = Rn[q]; }
    auto upd = [&](const double* w, double* f, int xa, int xb) { if (xa) for (int j = 0; j < L; j++) f[j] += xa * w[(size_t)a * L + j]; if (xb) for (int j = 0; j < L; j++) f[j] += xb * w[(size_t)b * L + j]; };
    upd(m->w, fq.data(), Q(na) - Q(s[a]), Q(nb_) - Q(s[b])); upd(m->u, fs.data(), Sz(na) - Sz(s[a]), Sz(nb_) - Sz(s[b])); upd(m->v, fp.data(), Pd(na) - Pd(s[a]), Pd(nb_) - Pd(s[b]));
    lj += dj; s[a] = na; s[b] = nb_;
    for (int e = 0; e < 2; e++) { int i = e ? b : a; for (int t = 0; t < 2; t++) { code[t][i] = star(i, t); for (int d = 0; d < 4; d++) { int j = m->nn[4 * i + d]; code[t][j] = star(j, t); } } }
  }

  void feat_init() { if (!ft) return; V.assign((size_t)L*ft->nf, 0); Vn.assign((size_t)L*ft->nf, 0); Qc.assign(L,0); Qn.assign(L,0); seen.assign(L,0);
    for (int f = 0; f < ft->nf; f++) for (int i = 0; i < L; i++) { double v = 0; const float* w = ft->W + ((size_t)f*L+i)*L; for (int j = 0; j < L; j++) if (w[j]) v += w[j]*Aval(ft->src[f], s[j], ft->stag[j]); V[(size_t)i*ft->nf+f] = v; }
    Fval = 0; for (int i = 0; i < L; i++) { Qc[i] = centreQ(i, s[i], &V[(size_t)i*ft->nf]); Fval += Qc[i]; } }
  double centreQ(int i, int st, const double* v) const { double q = 0; for (int k = 0; k < ft->nt; k++) { const int* t = ft->term+3*k; q += ft->lam[k]*Bval(t[0], st)*v[t[1]]*v[t[2]]; } return q; }
  double deltaF(int a_, int b_, int na_, int nb_) {  // F(new)-F(old); fills touched/Vn for applyF
    touched.clear(); seenTok++;
    for (int e = 0; e < 2; e++) { int j = e?b_:a_; for (int z = 0; z < ft->touchn[j]; z++) { int i = ft->touch[j*ft->T+z]; if (seen[i] != seenTok) { seen[i]=seenTok; touched.push_back(i); } } }
    double dF = 0;
    for (int i : touched) { double* vn = &Vn[(size_t)i*ft->nf]; const double* v = &V[(size_t)i*ft->nf]; memcpy(vn, v, sizeof(double)*ft->nf);
      for (int e = 0; e < 2; e++) { int j = e?b_:a_, nst = e?nb_:na_; if (nst == s[j]) continue;
        for (int f = 0; f < ft->nf; f++) { float w = ft->W[((size_t)f*L+i)*L+j]; if (w) vn[f] += w*(Aval(ft->src[f], nst, ft->stag[j]) - Aval(ft->src[f], s[j], ft->stag[j])); } }
      int sn = i==a_?na_:i==b_?nb_:s[i]; Qn[i] = centreQ(i, sn, vn); dF += Qn[i] - Qc[i]; }
    return dF; }

  void deltaO(int a_, int b_, int na_, int nb_, double coef, double* dO) {  // dO[k] += coef * (F_k(new)-F_k(old))
    touched.clear(); seenTok++;
    for (int e = 0; e < 2; e++) { int j = e?b_:a_; for (int z = 0; z < ft->touchn[j]; z++) { int i = ft->touch[j*ft->T+z]; if (seen[i] != seenTok) { seen[i]=seenTok; touched.push_back(i); } } }
    for (int i : touched) { double* vn = &Vn[(size_t)i*ft->nf]; const double* v = &V[(size_t)i*ft->nf]; memcpy(vn, v, sizeof(double)*ft->nf);
      for (int e = 0; e < 2; e++) { int j = e?b_:a_, nst = e?nb_:na_; if (nst == s[j]) continue;
        for (int f = 0; f < ft->nf; f++) { float w = ft->W[((size_t)f*L+i)*L+j]; if (w) vn[f] += w*(Aval(ft->src[f], nst, ft->stag[j]) - Aval(ft->src[f], s[j], ft->stag[j])); } }
      int sn = i==a_?na_:i==b_?nb_:s[i];
      for (int k = 0; k < ft->nt; k++) { const int* t = ft->term+3*k; dO[k] += coef*(Bval(t[0],sn)*vn[t[1]]*vn[t[2]] - Bval(t[0],s[i])*v[t[1]]*v[t[2]]); } } }
  double elocD(double* dO) {  // dressed eloc and d eloc/d lam_k at current lam
    cache(); double e = 0; for (int i = 0; i < L; i++) if (s[i] == 3) e += m->U;
    for (int k = 0; k < ft->nt; k++) dO[k] = 0;
    for (int i = 0; i < L; i++) for (int d = 0; d < 4; d++) { int j = m->nn[4*i+d]; for (int bit = 1; bit <= 2; bit++) if ((s[i]&bit) && !(s[j]&bit)) {
      double pr = prepare(i, j, s[i]^bit, s[j]^bit); double ex = exp(deltaF(i, j, s[i]^bit, s[j]^bit)); e -= pr*ex; deltaO(i, j, s[i]^bit, s[j]^bit, -pr*ex, dO); } }
    cached = false; return e; }
  void applyF(double dF) { for (int i : touched) { memcpy(&V[(size_t)i*ft->nf], &Vn[(size_t)i*ft->nf], sizeof(double)*ft->nf); Qc[i] = Qn[i]; } Fval += dF; }
  void sweep(double pswap, double pany) {                     // L proposals: swap neighbours, swap any two sites, or hop one electron
    for (int q = 0; q < L; q++) {
      double c = r.uni(); int i = r.below(L), j, x, y;
      if (c < pswap + pany) { j = c < pswap ? m->nn[4 * i + r.below(4)] : (i + 1 + r.below(L - 1)) % L; x = s[j]; y = s[i]; if (x == y) continue; }
      else { j = m->nn[4 * i + r.below(4)]; int bit = 1 + r.below(2); if (!((s[i] ^ s[j]) & bit)) continue; x = s[i] ^ bit; y = s[j] ^ bit; }
      prop++; double v = prepare(i, j, x, y); double dF = ft ? deltaF(i, j, x, y) : 0; if (r.uni() < v * v * exp(2*dF)) { accept(); if (ft) applyF(dF); acc++; }
    }
  }
  double eloc() {
    cache();
    double e = 0; for (int i = 0; i < L; i++) if (s[i] == 3) e += m->U;
    for (int i = 0; i < L; i++) for (int d = 0; d < 4; d++) { int j = m->nn[4 * i + d]; for (int bit = 1; bit <= 2; bit++) if ((s[i] & bit) && !(s[j] & bit)) { double pr = prepare(i, j, s[i] ^ bit, s[j] ^ bit); e -= ft ? pr * exp(deltaF(i, j, s[i] ^ bit, s[j] ^ bit)) : pr; } }
    cached = false; return e;
  }
  double logpsi() const { return logdet + lj; }
};
template <class R> static int run_(const Pars* p, int nc, int8_t* conf, uint64_t* rng, int burn, int ns, int thin, double pswap, double pany, int every, int8_t* oc, double* oe, double* ol, double* info, const Feat* ft = nullptr) {
  Model m; *(Pars*)&m = *p; m.prep(); scipy_openblas_set_num_threads64_(1); int L = m.L, bad = 0; double worst = 0; long A = 0, P = 0;
  #pragma omp parallel reduction(+ : bad, A, P) reduction(max : worst)
  { Chain<R> c; c.init(&m);
    #pragma omp for schedule(dynamic, 1)
    for (int z = 0; z < nc; z++) {
      memcpy(c.s.data(), conf + (size_t)z * L, L); memcpy(c.r.s, rng + 4 * z, 32); c.acc = c.prop = 0; c.ft = ft; if (!c.refresh()) { bad++; continue; } c.feat_init();
      int t = 0; auto step = [&]() { c.sweep(pswap, pany); if (++t % every == 0) { double o = c.logpsi(); if (!c.refresh()) { bad++; return; } worst = std::max(worst, fabs(o - c.logpsi())); } };
      for (int q = 0; q < burn; q++) step();
      for (int q = 0; q < ns; q++) { for (int y = 0; y < thin; y++) step(); size_t o = (size_t)q * nc + z; if (oc) memcpy(oc + o * L, c.s.data(), L); if (oe) oe[o] = c.eloc(); if (ol) ol[o] = c.logpsi() + c.Fval; }
      memcpy(conf + (size_t)z * L, c.s.data(), L); memcpy(rng + 4 * z, c.r.s, 32); A += c.acc; P += c.prop;
    } }
  info[0] = P ? (double)A / P : 0; info[1] = worst; info[2] = bad; return bad;
}
extern "C" {
int crun(int single, const Pars* p, int nc, int8_t* conf, uint64_t* rng, int burn, int ns, int thin, double pswap, double pany, int every, int8_t* oc, double* oe, double* ol, double* info) {
  return single ? run_<float>(p, nc, conf, rng, burn, ns, thin, pswap, pany, every, oc, oe, ol, info) : run_<double>(p, nc, conf, rng, burn, ns, thin, pswap, pany, every, oc, oe, ol, info); }
// Energies, log|psi|, sign and derivatives O[n][nP] tied by class maps (class < 0: not a parameter):
//   cb (KB), cf0 (1024), cfm (1024), chop (4,4,4), ckap (5,2,4), cja (1024), cO (2L,2L) with weights gO for Phi <- (1 + X) Phi, cJ (3,L,L).
int ceval(const Pars* p, int n, const int8_t* conf, double* oe, double* ol, int* osg, int nP, const int* cb, const int* cf0, const int* cfm, const int* chop, const int* ckap, const int* cja, const int* cO, const float* gO, const int* cJ, float* O) {
  Model m; *(Pars*)&m = *p; m.prep(); scipy_openblas_set_num_threads64_(1); int L = m.L, C = 2 * L, bad = 0, KB = m.KB;
  #pragma omp parallel reduction(+ : bad)
  { Chain<double> c; c.init(&m); std::vector<double> H((size_t)C * C), g(nP + 1);
    #pragma omp for schedule(dynamic, 1)
    for (int z = 0; z < n; z++) {
      memcpy(c.s.data(), conf + (size_t)z * L, L);
      if (!c.refresh()) { bad++; ol[z] = -INFINITY; osg[z] = 0; if (oe) oe[z] = NAN; if (O) memset(O + (size_t)z * nP, 0, sizeof(float) * nP); continue; }
      if (oe) oe[z] = c.eloc(); ol[z] = c.logpsi(); osg[z] = c.sg; if (!O) continue;
      std::fill(g.begin(), g.end(), 0.0); std::fill(H.begin(), H.end(), 0.0); double* o = g.data() + 1; const int8_t* s = c.s.data(); c.cache();
      for (int k = 0; k < m.N; k++) { int r = c.at[k], t = r / L, i = r - t * L, pr = s[i] == 3; const double* e = &c.TEr[(size_t)k * C]; for (int d = 0; d < KB; d++) { int j = m.nbB[i * KB + d]; double x = e[t * L + j]; o[cb[d]] += x; if (d < 5) o[ckap[(d * 2 + pr) * 4 + c.st(s[j], t)]] += x; } }
      for (int a = 0; a < C; a++) {
        const double *y = &c.G[(size_t)a * C], *E = &c.E[(size_t)a * ES]; const int* t = &m.tg[a * ES]; int cd = c.code[a / L][a % L], x = cd & 3; double D = E[0], v = 0; for (int e = 0; e < ES; e++) v += E[e] * y[t[e]];
        o[cf0[cd]] += v; o[cfm[cd]] += D * m.prof[a % L] * y[t[1]]; for (int d = 0; d < 4; d++) o[chop[(d * 4 + x) * 4 + (cd / PW[d + 1] & 3)]] += D * y[t[2 + d]];
        for (int e = 0; e < ES; e++) { double q = E[e]; if (q == 0) continue; double* h = &H[(size_t)t[e] * C];     // H[b'][b] = sum_a E(a, b') G[a][b]
          #pragma omp simd
          for (int b = 0; b < C; b++) h[b] += q * y[b]; }
      }
      for (size_t q = 0; q < H.size(); q++) o[cO[q]] += gO[q] * H[q];
      for (int a = 0; a < L; a++) { o[cja[c.code[0][a]]] += 1; double x[3] = {(double)Q(s[a]), (double)Sz(s[a]), (double)Pd(s[a])}; for (int f = 0; f < 3; f++) if (x[f] != 0) { const int* cj = cJ + ((size_t)f * L + a) * L; for (int b = 0; b < L; b++) o[cj[b]] += 0.5 * x[f] * (f == 0 ? Q(s[b]) : f == 1 ? Sz(s[b]) : Pd(s[b])); } }
      for (int k = 0; k < nP; k++) O[(size_t)z * nP + k] = (float)o[k];
    } }
  return bad; }
// local one-body elements for screening new terms: nu[n][2L] = sum_b E(a,b) G[a][b] (a field on a), mu[n][2L] = D_a G[a][other spin of a], g[n][2L][KS] = G[a][a + d] D_a,
//   k_[n][2L][KS][2] = TE[row of r][j + spin] for the j in slot d of r, same / other spin (0 if r is empty)
int clocal(const Pars* p, int n, const int8_t* conf, double* oe, int KS, float* nu, float* mu, float* g, float* k_) {
  Model m; *(Pars*)&m = *p; m.prep(); scipy_openblas_set_num_threads64_(1); int L = m.L, C = 2 * L, bad = 0;
  #pragma omp parallel reduction(+ : bad)
  { Chain<double> c; c.init(&m);
    #pragma omp for schedule(dynamic, 1)
    for (int z = 0; z < n; z++) {
      memcpy(c.s.data(), conf + (size_t)z * L, L); if (!c.refresh()) { bad++; continue; } oe[z] = c.eloc(); c.cache();
      for (int a = 0; a < C; a++) { int i = a % L, o = a - i, k = c.idx[a]; const double *y = &c.G[(size_t)a * C], *E = &c.E[(size_t)a * ES]; double v = 0; for (int e = 0; e < ES; e++) v += E[e] * y[m.tg[a * ES + e]]; nu[(size_t)z * C + a] = (float)v; mu[(size_t)z * C + a] = (float)(E[0] * y[L - o + i]);
        for (int d = 0; d < KS; d++) { int j = m.nbB[i * m.KB + d]; size_t q = ((size_t)z * C + a) * KS + d; g[q] = (float)(E[0] * y[o + j]); k_[2 * q] = k < 0 ? 0.f : (float)c.TEr[(size_t)k * C + o + j]; k_[2 * q + 1] = k < 0 ? 0.f : (float)c.TEr[(size_t)k * C + L - o + j]; } }
    } }
  return bad; }
void cthreads(int n) { scipy_openblas_set_num_threads64_(n); }
int crun2(int single, const Pars* p, int nc, int8_t* conf, uint64_t* rng, int burn, int ns, int thin, double pswap, double pany, int every, int8_t* oc, double* oe, double* ol, double* info,
          int nf, int nt, int T, const int* src, const int* term, const int* touch, const int* touchn, const float* W, const double* lam, const double* stag) {
  Feat ft{nf, nt, T, src, term, touch, touchn, W, lam, stag};
  return single ? run_<float>(p, nc, conf, rng, burn, ns, thin, pswap, pany, every, oc, oe, ol, info, &ft) : run_<double>(p, nc, conf, rng, burn, ns, thin, pswap, pany, every, oc, oe, ol, info, &ft); }
int cevalD(const Pars* p, int n, const int8_t* conf, double* oe, double* oF, float* oD,
           int nf, int nt, int T, const int* src, const int* term, const int* touch, const int* touchn, const float* W, const double* lam, const double* stag) {
  Model m; *(Pars*)&m = *p; m.prep(); scipy_openblas_set_num_threads64_(1); int L = m.L, bad = 0; Feat ft{nf, nt, T, src, term, touch, touchn, W, lam, stag};
  #pragma omp parallel reduction(+ : bad)
  { Chain<double> c; c.init(&m); c.ft = &ft; std::vector<double> dO(nt);
    #pragma omp for schedule(dynamic, 1)
    for (int z = 0; z < n; z++) { memcpy(c.s.data(), conf + (size_t)z * L, L); if (!c.refresh()) { bad++; continue; } c.feat_init(); oe[z] = c.elocD(dO.data()); oF[z] = c.Fval; for (int k = 0; k < nt; k++) oD[(size_t)z*nt+k] = (float)dO[k]; } }
  return bad; }
int ceval2(const Pars* p, int n, const int8_t* conf, double* oe, double* ol, double* oF,
           int nf, int nt, int T, const int* src, const int* term, const int* touch, const int* touchn, const float* W, const double* lam, const double* stag) {
  Model m; *(Pars*)&m = *p; m.prep(); scipy_openblas_set_num_threads64_(1); int L = m.L, bad = 0; Feat ft{nf, nt, T, src, term, touch, touchn, W, lam, stag};
  #pragma omp parallel reduction(+ : bad)
  { Chain<double> c; c.init(&m); c.ft = &ft;
    #pragma omp for schedule(dynamic, 1)
    for (int z = 0; z < n; z++) { memcpy(c.s.data(), conf + (size_t)z * L, L); if (!c.refresh()) { bad++; continue; } c.feat_init(); oe[z] = c.eloc(); ol[z] = c.logpsi() + c.Fval; oF[z] = c.Fval; } }
  return bad; }
}
