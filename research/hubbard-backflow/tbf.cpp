// VMC engine for propagator-backflow states whose moments lie in the plane (spins mixed in the orbitals): one determinant,
//   psi(x) = sign * J(x) * det M(x),  M[k][m] = sum_c B[r_k, c] D[c](x) Phi[c][m],  c = (spin, site) = spin * L + site,
//   r_k the spin orbitals filled in x. B is short ranged and keeps the spin (KB slots per site). Phi (2L, N) mixes spins.
//   log D[c](x) = h0[c][x_a] + sum_d h[c][d][x_a][x_nb(a,d)]
//   log J = 1/2 (q w q + s u s + p v p),  q = n - 1, s = n_up - n_dn, p = q^2.   Site states: 0 empty, 1 up, 2 down, 3 both.
// Kept: T[k][c] = (Phi M^-1)[c][k]. A move that replaces m rows and changes the field on A spin orbitals is a determinant of size A + m.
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

struct Pars {                      // plain pointers from Python
  int L, N, K, KB; double U;
  const int *nn, *nb, *nbB;        // hop neighbours (L,4), field neighbours (L,K), B slots (L,KB)
  const double *Phi, *B, *h0, *h, *w, *u, *v;   // (2L,N), (2,L,KB), (2,L,4), (2,L,K,4,4), (L,L) x 3
};
struct Model : Pars {
  std::vector<std::vector<int>> rnb;                          // sites whose field looks at a site
  std::vector<std::vector<std::pair<int, int>>> rB;           // rB[a]: (i, slot) with nbB[i][slot] = a
  std::vector<double> Bd;                                     // dense copy of B: Bd[spin][i][a]
  void prep() {
    rnb.resize(L); rB.resize(L);
    for (int j = 0; j < L; j++) { for (int d = 0; d < K; d++) rnb[nb[j * K + d]].push_back(j); for (int d = 0; d < KB; d++) rB[nbB[j * KB + d]].push_back({j, d}); }
    Bd.assign((size_t)2 * L * L, 0); for (int c = 0; c < 2 * L; c++) for (int d = 0; d < KB; d++) Bd[(size_t)c * L + nbB[(c % L) * KB + d]] += b(c, d);
  }
  double b(int c, int d) const { return B[(size_t)c * KB + d]; }
};

template <class R> struct Chain {
  const Model* m; int L, N, C;                                // C = 2L
  std::vector<int8_t> s; std::vector<R> T, U_, V_, X_, G; bool cached = false; std::vector<int> at, idx; std::vector<double> D, ld, fq, fs, fp, M, W, work; std::vector<I> piv;
  double lj, logdet; int sg; Rng r; long acc = 0, prop = 0;
  int a, b, na, nb_; double dj;                               // the move being looked at
  int nA, A[RM], nm, mk[2], mi[2], mj[2]; double dD[RM], nl[RM], S[RM * RM], det;

  void init(const Model* m_) {
    m = m_; L = m->L; N = m->N; C = 2 * L; s.assign(L, 0); T.assign((size_t)N * C, 0); at.assign(N, 0); idx.assign(C, -1); D.assign(C, 0); ld = D;
    fq.assign(L, 0); fs = fq; fp = fq; U_.assign((size_t)RM * C, 0); V_.assign((size_t)RM * N, 0); X_ = V_;
  }
  double field(int c) const {
    int i = c % L; const int8_t* st = s.data(); double x = m->h0[c * 4 + st[i]]; const double* h = m->h + (size_t)c * m->K * 16 + 4 * st[i];
    for (int d = 0; d < m->K; d++) x += h[16 * d + st[m->nb[i * m->K + d]]];
    return x;
  }
  bool refresh() {
    cached = false; int k = 0; std::fill(idx.begin(), idx.end(), -1); const int KB = m->KB;
    for (int c = 0; c < C; c++) if (s[c % L] >> (c / L) & 1) { if (k >= N) return false; at[k] = c; idx[c] = k++; }
    if (k != N) return false;
    for (int c = 0; c < C; c++) { ld[c] = field(c); D[c] = exp(ld[c]); }
    M.assign((size_t)N * N, 0); piv.resize(N);
    for (int q = 0; q < N; q++) for (int d = 0; d < KB; d++) {
      int c = at[q], o = c / L * L, j = o + m->nbB[(c - o) * KB + d]; double x = m->b(c, d) * D[j]; if (x == 0) continue;
      double* y = &M[(size_t)q * N]; const double* p = m->Phi + (size_t)j * N; for (int z = 0; z < N; z++) y[z] += x * p[z];
    }
    I n = N, info; scipy_dgetrf_64_(&n, &n, M.data(), &n, piv.data(), &info); if (info) return false;
    logdet = 0; sg = 1; for (int i = 0; i < N; i++) { double d = M[(size_t)i * N + i]; logdet += log(fabs(d)); if (d < 0) sg = -sg; if (piv[i] != i + 1) sg = -sg; }
    if (work.size() < 64 * (size_t)N) work.resize(64 * (size_t)N);
    I lw = work.size(); scipy_dgetri_64_(&n, M.data(), &n, piv.data(), work.data(), &lw, &info); if (info) return false;
    W.resize((size_t)N * C); gemm(1, 1, N, C, N, 1.0, M.data(), N, m->Phi, N, 0.0, W.data(), C);
    for (size_t q = 0; q < W.size(); q++) T[q] = (R)W[q];
    lj = 0;
    for (int i = 0; i < L; i++) {
      double x = 0, y = 0, p = 0; const double *w = m->w + (size_t)i * L, *u = m->u + (size_t)i * L, *v = m->v + (size_t)i * L;
      for (int j = 0; j < L; j++) { x += w[j] * Q(s[j]); y += u[j] * Sz(s[j]); p += v[j] * Pd(s[j]); }
      fq[i] = x; fs[i] = y; fp[i] = p; lj += 0.5 * (x * Q(s[i]) + y * Sz(s[i]) + p * Pd(s[i]));
    }
    return true;
  }
  int newrow(int i, int& c) const { for (int q = 0; q < nm; q++) { if (c == mi[q]) return -1; if (c == mj[q]) return mk[q]; } (void)i; return idx[c]; }  // row that spin orbital c has after the move
  void cache() {                                              // G[y][c] = sum_k B[r_k, y] T[k][c]; makes prepare cheap until the next accept
    G.assign((size_t)C * C, 0);
    for (int k = 0; k < N; k++) { int r = at[k], c0 = r / L * L; const R* Tk = &T[(size_t)k * C]; for (int d = 0; d < m->KB; d++) { R x = (R)m->b(r, d); if (x == 0) continue; R* y = &G[(size_t)(c0 + m->nbB[(r - c0) * m->KB + d]) * C];
      #pragma omp simd
      for (int q = 0; q < C; q++) y[q] += x * Tk[q]; } }
    cached = true;
  }
  double prepare(int a_, int b_, int na_, int nb2) {          // sites a, b take the states na, nb; returns psi'/psi
    a = a_; b = b_; na = na_; nb_ = nb2; const int oa = s[a], ob = s[b], KB = m->KB;
    auto quad = [&](const double* w, const double* f, int xa, int xb) { return xa * f[a] + xb * f[b] + 0.5 * (xa * xa * w[(size_t)a * L + a] + xb * xb * w[(size_t)b * L + b]) + xa * xb * w[(size_t)a * L + b]; };
    dj = quad(m->w, fq.data(), Q(na) - Q(oa), Q(nb2) - Q(ob)) + quad(m->u, fs.data(), Sz(na) - Sz(oa), Sz(nb2) - Sz(ob)) + quad(m->v, fp.data(), Pd(na) - Pd(oa), Pd(nb2) - Pd(ob));
    nm = 0;
    for (int t = 0; t < 2; t++) if ((oa ^ na) >> t & 1) { bool from = oa >> t & 1; mi[nm] = t * L + (from ? a : b); mj[nm] = t * L + (from ? b : a); mk[nm] = idx[mi[nm]]; nm++; }
    s[a] = na; s[b] = nb2; nA = 0;
    auto look = [&](int i) { for (int t = 0; t < 2; t++) { int c = t * L + i; for (int q = 0; q < nA; q++) if (A[q] == c) return; double x = field(c); if (fabs(x - ld[c]) > 1e-13) { if (nA > RM - 3) abort(); A[nA] = c; nl[nA] = x; dD[nA++] = exp(x) - D[c]; } } };
    look(a); look(b); for (int i : m->rnb[a]) look(i); for (int i : m->rnb[b]) look(i);
    s[a] = oa; s[b] = ob;
    const int n = nA + nm;
    if (cached) for (int y = 0; y < nA; y++) {                // same as below, from G and the rows that move
      const int c0 = A[y] / L * L, i = A[y] - c0; const R* g = &G[(size_t)A[y] * C]; double bn[2] = {0}, bd[2] = {0};
      for (int e = 0; e < nm; e++) { if (mj[e] / L * L == c0) bn[e] = m->Bd[(size_t)mj[e] * L + i]; bd[e] = bn[e]; if (mi[e] / L * L == c0) bd[e] -= m->Bd[(size_t)mi[e] * L + i]; }
      for (int q = 0; q < nA; q++) { double v = g[A[q]]; for (int e = 0; e < nm; e++) if (bd[e] != 0) v += bd[e] * T[(size_t)mk[e] * C + A[q]]; S[q * n + y] = dD[q] * v + (q == y); }
      for (int q = 0; q < nm; q++) { double v = rowval(mj[q], g) - bn[q]; for (int e = 0; e < nm; e++) if (bd[e] != 0) v += bd[e] * rowval(mj[q], &T[(size_t)mk[e] * C]); S[(nA + q) * n + y] = v; }
    }
    else for (int y = 0; y < nA; y++) {                       // S = 1 + V M^-1 U, columns of the changed fields
      double col[RM] = {0}; int c0 = A[y] / L * L;
      for (auto& e : m->rB[A[y] - c0]) {
        int c = c0 + e.first, k = newrow(0, c); if (k < 0) continue; double x = m->b(c, e.second); if (x == 0) continue;
        const R* Tk = &T[(size_t)k * C]; for (int q = 0; q < nA; q++) col[q] += x * Tk[A[q]];
        for (int q = 0; q < nm; q++) col[nA + q] += x * (rowval(mj[q], Tk) - (k == mk[q]));
      }
      for (int q = 0; q < nA; q++) S[q * n + y] = dD[q] * col[q] + (q == y);
      for (int q = 0; q < nm; q++) S[(nA + q) * n + y] = col[nA + q];
    }
    for (int y = 0; y < nm; y++) { const R* Tk = &T[(size_t)mk[y] * C]; for (int q = 0; q < nA; q++) S[q * n + nA + y] = dD[q] * Tk[A[q]]; for (int q = 0; q < nm; q++) S[(nA + q) * n + nA + y] = rowval(mj[q], Tk); }
    (void)KB; double Z[RM * RM]; memcpy(Z, S, sizeof(double) * n * n); det = 1;
    for (int q = 0; q < n; q++) {
      int p = q; for (int x = q + 1; x < n; x++) if (fabs(Z[x * n + q]) > fabs(Z[p * n + q])) p = x;
      if (Z[p * n + q] == 0) { det = 0; break; }
      if (p != q) { det = -det; for (int y = q; y < n; y++) std::swap(Z[q * n + y], Z[p * n + y]); }
      det *= Z[q * n + q]; double id = 1 / Z[q * n + q];
      for (int x = q + 1; x < n; x++) { double f = Z[x * n + q] * id; if (f != 0) for (int y = q + 1; y < n; y++) Z[x * n + y] -= f * Z[q * n + y]; }
    }
    return det * exp(dj);
  }
  double rowval(int c, const R* Tk) const { int o = c / L * L; double v = 0; const int* e = m->nbB + (size_t)(c - o) * m->KB; for (int d = 0; d < m->KB; d++) v += m->b(c, d) * D[o + e[d]] * Tk[o + e[d]]; return v; }   // (B D Phi M^-1)[c][k]
  void accept() {
    cached = false;
    const int n = nA + nm; double Z[RM * RM], Si[RM * RM] = {0}; memcpy(Z, S, sizeof(double) * n * n); for (int x = 0; x < n; x++) Si[x * n + x] = 1;
    for (int q = 0; q < n; q++) {
      int p = q; for (int x = q + 1; x < n; x++) if (fabs(Z[x * n + q]) > fabs(Z[p * n + q])) p = x;
      if (p != q) for (int y = 0; y < n; y++) { std::swap(Z[q * n + y], Z[p * n + y]); std::swap(Si[q * n + y], Si[p * n + y]); }
      double id = 1 / Z[q * n + q]; for (int y = 0; y < n; y++) { Z[q * n + y] *= id; Si[q * n + y] *= id; }
      for (int x = 0; x < n; x++) if (x != q) { double f = Z[x * n + q]; if (f != 0) for (int y = 0; y < n; y++) { Z[x * n + y] -= f * Z[q * n + y]; Si[x * n + y] -= f * Si[q * n + y]; } }
    }
    for (int y = 0; y < nA; y++) {                            // rows of U^T T
      R* o = &U_[(size_t)y * C]; memset(o, 0, sizeof(R) * C); int c0 = A[y] / L * L;
      for (auto& e : m->rB[A[y] - c0]) { int c = c0 + e.first, k = newrow(0, c); if (k < 0) continue; R x = (R)m->b(c, e.second); if (x == 0) continue; const R* Tk = &T[(size_t)k * C];
        #pragma omp simd
        for (int q = 0; q < C; q++) o[q] += x * Tk[q]; }
      R f = (R)dD[y]; R* v = &V_[(size_t)y * N]; int c = A[y]; for (int k = 0; k < N; k++) v[k] = f * T[(size_t)k * C + c];
    }
    for (int y = 0; y < nm; y++) { memcpy(&U_[(size_t)(nA + y) * C], &T[(size_t)mk[y] * C], sizeof(R) * C); R* v = &V_[(size_t)(nA + y) * N]; for (int k = 0; k < N; k++) v[k] = (R)rowval(mj[y], &T[(size_t)k * C]); v[mk[y]] -= 1; }
    R Sr[RM * RM]; for (int x = 0; x < n * n; x++) Sr[x] = (R)Si[x];
    gemm(0, 0, n, N, n, (R)1, Sr, n, V_.data(), N, (R)0, X_.data(), N); gemm(1, 0, N, C, n, (R)-1, X_.data(), N, U_.data(), C, (R)1, T.data(), C);
    logdet += log(fabs(det)); if (det < 0) sg = -sg;
    for (int x = 0; x < nA; x++) { ld[A[x]] = nl[x]; D[A[x]] = exp(nl[x]); }
    for (int y = 0; y < nm; y++) { idx[mi[y]] = -1; idx[mj[y]] = mk[y]; at[mk[y]] = mj[y]; }
    auto upd = [&](const double* w, double* f, int xa, int xb) { if (xa) for (int j = 0; j < L; j++) f[j] += xa * w[(size_t)a * L + j]; if (xb) for (int j = 0; j < L; j++) f[j] += xb * w[(size_t)b * L + j]; };
    upd(m->w, fq.data(), Q(na) - Q(s[a]), Q(nb_) - Q(s[b])); upd(m->u, fs.data(), Sz(na) - Sz(s[a]), Sz(nb_) - Sz(s[b])); upd(m->v, fp.data(), Pd(na) - Pd(s[a]), Pd(nb_) - Pd(s[b]));
    lj += dj; s[a] = na; s[b] = nb_;
  }
  void sweep(double pswap, double pany) {                     // L proposals: swap neighbours, swap any two sites, or hop one electron
    for (int q = 0; q < L; q++) {
      double c = r.uni(); int i = r.below(L), j, x, y;
      if (c < pswap + pany) { j = c < pswap ? m->nn[4 * i + r.below(4)] : (i + 1 + r.below(L - 1)) % L; x = s[j]; y = s[i]; if (x == y) continue; }
      else { j = m->nn[4 * i + r.below(4)]; int bit = 1 + r.below(2); if (!((s[i] ^ s[j]) & bit)) continue; x = s[i] ^ bit; y = s[j] ^ bit; }
      prop++; double v = prepare(i, j, x, y); if (r.uni() < v * v) { accept(); acc++; }
    }
  }
  double eloc() {
    cache();
    double e = 0; for (int i = 0; i < L; i++) if (s[i] == 3) e += m->U;
    for (int i = 0; i < L; i++) for (int d = 0; d < 4; d++) { int j = m->nn[4 * i + d]; for (int bit = 1; bit <= 2; bit++) if ((s[i] & bit) && !(s[j] & bit)) e -= prepare(i, j, s[i] ^ bit, s[j] ^ bit); }
    cached = false; return e;
  }
  double logpsi() const { return logdet + lj; }
};
template <class R> static int run_(const Pars* p, int nc, int8_t* conf, uint64_t* rng, int burn, int ns, int thin, double pswap, double pany, int every, int8_t* oc, double* oe, double* ol, double* info) {
  Model m; *(Pars*)&m = *p; m.prep(); scipy_openblas_set_num_threads64_(1); int L = m.L, bad = 0; double worst = 0; long A = 0, P = 0;
  #pragma omp parallel reduction(+ : bad, A, P) reduction(max : worst)
  { Chain<R> c; c.init(&m);
    #pragma omp for schedule(dynamic, 1)
    for (int z = 0; z < nc; z++) {
      memcpy(c.s.data(), conf + (size_t)z * L, L); memcpy(c.r.s, rng + 4 * z, 32); c.acc = c.prop = 0; if (!c.refresh()) { bad++; continue; }
      int t = 0; auto step = [&]() { c.sweep(pswap, pany); if (++t % every == 0) { double o = c.logpsi(); if (!c.refresh()) { bad++; return; } worst = std::max(worst, fabs(o - c.logpsi())); } };
      for (int q = 0; q < burn; q++) step();
      for (int q = 0; q < ns; q++) { for (int y = 0; y < thin; y++) step(); size_t o = (size_t)q * nc + z; if (oc) memcpy(oc + o * L, c.s.data(), L); if (oe) oe[o] = c.eloc(); if (ol) ol[o] = c.logpsi(); }
      memcpy(conf + (size_t)z * L, c.s.data(), L); memcpy(rng + 4 * z, c.r.s, 32); A += c.acc; P += c.prop;
    } }
  info[0] = P ? (double)A / P : 0; info[1] = worst; info[2] = bad; return bad;
}
extern "C" {
int trun(int single, const Pars* p, int nc, int8_t* conf, uint64_t* rng, int burn, int ns, int thin, double pswap, double pany, int every, int8_t* oc, double* oe, double* ol, double* info) {
  return single ? run_<float>(p, nc, conf, rng, burn, ns, thin, pswap, pany, every, oc, oe, ol, info) : run_<double>(p, nc, conf, rng, burn, ns, thin, pswap, pany, every, oc, oe, ol, info); }
// Energies, log|psi|, sign and derivatives O[n][nP] tied by class maps (class < 0: not a parameter):
//   cB (2,L,KB) with weights gB, cH0 (2,L,4), cH (2,L,K,4,4), cO (2L,2L) with weights gO for Phi <- (1 + X) Phi, cJ (3,L,L).
int teval(const Pars* p, int n, const int8_t* conf, double* oe, double* ol, int* osg, int nP, const int* cB, const float* gB, const int* cH0, const int* cH, const int* cO, const float* gO, const int* cJ, float* O) {
  Model m; *(Pars*)&m = *p; m.prep(); scipy_openblas_set_num_threads64_(1); int L = m.L, C = 2 * L, bad = 0, K = m.K, KB = m.KB;
  #pragma omp parallel reduction(+ : bad)
  { Chain<double> c; c.init(&m); std::vector<double> G((size_t)C * C), g(nP + 1);
    #pragma omp for schedule(dynamic, 1)
    for (int z = 0; z < n; z++) {
      memcpy(c.s.data(), conf + (size_t)z * L, L);
      if (!c.refresh()) { bad++; ol[z] = -INFINITY; osg[z] = 0; if (oe) oe[z] = NAN; if (O) memset(O + (size_t)z * nP, 0, sizeof(float) * nP); continue; }
      if (oe) oe[z] = c.eloc(); ol[z] = c.logpsi(); osg[z] = c.sg; if (!O) continue;
      std::fill(g.begin(), g.end(), 0.0); std::fill(G.begin(), G.end(), 0.0); double* o = g.data() + 1; const int8_t* s = c.s.data();
      for (int k = 0; k < m.N; k++) {                         // G[a][b] = sum_k B[r_k, a] T[k][b]
        int r = c.at[k], c0 = r / L * L; const double* Tk = &c.T[(size_t)k * C];
        for (int d = 0; d < KB; d++) { int a = c0 + m.nbB[(r - c0) * KB + d]; size_t q = (size_t)r * KB + d; o[cB[q]] += gB[q] * c.D[a] * Tk[a]; double x = m.B[q]; if (x == 0) continue; double* y = &G[(size_t)a * C];
          #pragma omp simd
          for (int b = 0; b < C; b++) y[b] += x * Tk[b]; }
      }
      for (int a = 0; a < C; a++) {
        const double* y = &G[(size_t)a * C]; double Da = c.D[a], x = Da * y[a]; int i = a % L, si = s[i]; o[cH0[a * 4 + si]] += x;
        const int* h = cH + (size_t)a * K * 16 + 4 * si; for (int d = 0; d < K; d++) o[h[16 * d + s[m.nb[i * K + d]]]] += x;
        const int* co = cO + (size_t)a * C; const float* go = gO + (size_t)a * C; for (int b = 0; b < C; b++) o[co[b]] += go[b] * Da * y[b];
      }
      for (int a = 0; a < L; a++) { double x[3] = {(double)Q(s[a]), (double)Sz(s[a]), (double)Pd(s[a])}; for (int f = 0; f < 3; f++) if (x[f] != 0) { const int* cj = cJ + ((size_t)f * L + a) * L; for (int b = 0; b < L; b++) o[cj[b]] += 0.5 * x[f] * (f == 0 ? Q(s[b]) : f == 1 ? Sz(s[b]) : Pd(s[b])); } }
      for (int k = 0; k < nP; k++) O[(size_t)z * nP + k] = (float)o[k];
    } }
  return bad; }
// local one-body elements for screening new conditioned terms: g[n][2L][KS][2] = D_a sum_k B[r_k, a] T[k][b], b = nbB slot of a with the same / the other spin
//   (derivative for a gate element (a, b) next to Phi), and k_[n][2L][KS] = D_a T[k][a] for r_k = row spin orbital, a = its slot (0 if the row is empty): derivative for B[r, slot]
int tlocal(const Pars* p, int n, const int8_t* conf, double* oe, int KS, float* g, float* k_) {
  Model m; *(Pars*)&m = *p; m.prep(); scipy_openblas_set_num_threads64_(1); int L = m.L, C = 2 * L, bad = 0;
  #pragma omp parallel reduction(+ : bad)
  { Chain<double> c; c.init(&m);
    #pragma omp for schedule(dynamic, 1)
    for (int z = 0; z < n; z++) {
      memcpy(c.s.data(), conf + (size_t)z * L, L); if (!c.refresh()) { bad++; continue; } oe[z] = c.eloc(); c.cache();
      for (int a = 0; a < C; a++) { int i = a % L, o = a - i, k = c.idx[a]; for (int d = 0; d < KS; d++) { int j = m.nbB[i * m.KB + d]; size_t q = ((size_t)z * C + a) * KS + d;
        g[2 * q] = (float)(c.D[a] * c.G[(size_t)a * C + o + j]); g[2 * q + 1] = (float)(c.D[a] * c.G[(size_t)a * C + (L - o) + j]); k_[q] = k < 0 ? 0.f : (float)(c.D[o + j] * c.T[(size_t)k * C + o + j]); } }
    } }
  return bad; }
void tthreads(int n) { scipy_openblas_set_num_threads64_(n); }
}
