// Two-body response on the conditioned propagator state of cbf.cpp:  psi(x) = J(x) det[R(x) Phi] (c0 + c . f(x)),  R = P_x B(x) E(x).
//   G = (b Phi) (R Phi)^-1 (R g) = <c~+_a c~_b>, smoothed by g on the annihilation side and b on the creation side;  f = Wick products of G on a site or a bond, sorted by the
//   states of the two sites in x and the place in the stripe. Channels and tables are those of loc.cpp (N-04, two-body response), partner sites and hoppings are general here.
// A move is R' = R + U V with rank n (see cbf.cpp). With T = Phi M^-1, bT = b Phi M^-1, Q = g - T R g, S = 1 + V T U:   G' = G + (bT U) S^-1 (V Q),  Q' = Q - (T U) S^-1 (V Q).
#include "cbf.cpp"
static const int NTOT = 128;                                  // 0 oo,7 zz,14 xx,21 yy (7 each) | 28 ox(10) | 38 oz(6) | 44 n(10) 54 x(10) 64 z(6) | 70 hop(16) 86 hop*n_i(16) 102 hop*n_j(16) 118 pair hop(10)
static const int FL[4] = {0, 2, 1, 3}, OF[9] = {0, 7, 14, 21, 28, 38, 44, 54, 64};
static int EV[4][4], AS[4][4], OD[4][4]; static double OS[4][4];
static void tables() {
  static bool done = false; if (done) return; auto kind = [](int x) { return x == 0 ? 0 : x == 3 ? 2 : 1; };
  for (int a = 0; a < 4; a++) for (int b = 0; b < 4; b++) {
    int p = kind(a), q = kind(b); bool same = a == b; int lo = std::min(p, q), hi = std::max(p, q);
    EV[a][b] = (p == 1 && q == 1) ? (same ? 5 : 6) : lo == 0 && hi == 0 ? 0 : lo == 0 && hi == 2 ? 1 : lo == 2 ? 2 : lo == 0 ? 3 : 4;
    AS[a][b] = (p == 1 && q == 1) ? (same ? 8 : 9) : (p * 3 + q > 4 ? p * 3 + q - 1 : p * 3 + q);
    double sa = a == 1 ? 1 : a == 2 ? -1 : 0, sb = b == 1 ? 1 : b == 2 ? -1 : 0;
    if (p == 1 && q == 1) { OD[a][b] = same ? 4 : 5; OS[a][b] = sb; } else if (q == 1) { OD[a][b] = p == 0 ? 0 : 1; OS[a][b] = sb; } else if (p == 1) { OD[a][b] = q == 0 ? 2 : 3; OS[a][b] = sa; } else { OD[a][b] = 0; OS[a][b] = 0; }
  }
  done = true;
}
struct RPars { const double *g, *bPhi, *eta; int ns, ncl, nsh; const int *nbS, *shS, *bk, *ycl; };   // g (2L,2L; diagonal in spin), bPhi (2L,N), eta (L); nbS (L,ns) partner sites, shS (ns) table, bk (ns) slot of the reverse displacement, ycl (L) class of a site
struct Seg { int i, n, off; };
template <class R> struct RChain : Chain<R> {
  typedef Chain<R> B0; using B0::m; using B0::L; using B0::N; using B0::C; using B0::KB; using B0::s; using B0::E; using B0::nA; using B0::nC; using B0::nR; using B0::A; using B0::Cc; using B0::Rk; using B0::Rn; using B0::mv; using B0::rowB; using B0::dE; using B0::ul; using B0::un; using B0::kl; using B0::nk; using B0::S; using B0::a; using B0::b; using B0::na; using B0::nb_; using B0::cached; using B0::at; using B0::gu; using B0::X_; using B0::r;
  const RPars* q; std::vector<double> cft; double c0, cs, csn; std::vector<R> bTr, Q, Gl, Gn, X, Y, bG, EQ, Cs, pm, F_; std::vector<std::vector<Seg>> sg; std::vector<double> wk1, wk2, wk3; int n;
  void init(const Model* m_, const RPars* q_, const double* coef, double c0_) {
    B0::init(m_); q = q_; c0 = c0_; tables(); const int ns = q->ns; bTr.resize((size_t)N * C); Q.resize((size_t)C * C); Gl.resize((size_t)4 * L * ns); Gn = Gl; X.resize((size_t)RM * C); Y = X; Cs.assign((size_t)16 * ns * L, 0); pm.resize((size_t)8 * L); sg.assign(ns, {});
    for (int d = 0; d < ns; d++) for (int i = 0; i < L; i++) { int o = q->nbS[i * ns + d] - i; auto& v = sg[d]; if (v.size() && v.back().off == o) v.back().n++; else v.push_back({i, 1, o}); }
    if (coef) { cft.assign((size_t)q->ncl * q->nsh * 256, 0);
      for (int y = 0; y < q->ncl; y++) for (int h = 0; h < q->nsh; h++) for (int u = 0; u < 4; u++) for (int v = 0; v < 4; v++) {
        const double* c = coef + (size_t)(y * q->nsh + h) * NTOT; double* o = &cft[(size_t)((y * q->nsh + h) * 16 + u * 4 + v) * 16]; for (int e = 0; e < 9; e++) o[e] = c[OF[e] + (e < 4 ? EV[u][v] : (e == 5 || e == 8) ? OD[u][v] : AS[u][v])]; o[5] *= OS[u][v]; o[8] *= OS[u][v];
        if (h) { for (int t = 0; t < 2; t++) { int z = t ? FL[u] * 4 + FL[v] : u * 4 + v; o[9 + 3 * t] = c[70 + z]; o[10 + 3 * t] = c[86 + z]; o[11 + 3 * t] = c[102 + z]; } o[15] = c[118 + AS[u][v]]; } } }
  }
  void perm(int d, const R* x, R* o) const { for (auto& v : sg[d]) memcpy(o + v.i, x + v.i + v.off, sizeof(R) * v.n); }
  void setc(int i, int d) { const double* c = &cft[(size_t)((q->ycl[i] * q->nsh + q->shS[d]) * 16 + s[i] * 4 + s[q->nbS[i * q->ns + d]]) * 16]; for (int e = 0; e < 16; e++) Cs[(size_t)(d * 16 + e) * L + i] = (R)c[e]; }
  void patch() { for (int e = 0; e < 2; e++) { int i = e ? b : a; for (int d = 0; d < q->ns; d++) { setc(i, d); setc(q->nbS[i * q->ns + d], q->bk[d]); } } }
  // values of the 16 operators of bond (i, j) from the site blocks g, h, and A = G[(i,.),(j,.)], B = G[(j,.),(i,.)]
  double contract(const R* G) {
    double z = 0; const double* e_ = q->eta; const int L_ = L; R *h[4], *Aa[4]; for (int e = 0; e < 4; e++) { h[e] = &pm[(size_t)e * L]; Aa[e] = &pm[(size_t)(4 + e) * L]; } const R *u0 = G, *u1 = G + L, *u2 = G + 2 * L, *u3 = G + 3 * L;
    static thread_local std::vector<R> ev, ew; ev.assign(e_, e_ + L); ew.resize(L); const R* ei = ev.data(); R* ej = ew.data();
    for (int d = 0; d < q->ns; d++) {
      const R *b0 = G + (size_t)(d * 4) * L, *b1 = b0 + L, *b2 = b1 + L, *b3 = b2 + L; for (int e = 0; e < 4; e++) { perm(d, G + (size_t)e * L, h[e]); perm(d, G + (size_t)(q->bk[d] * 4 + e) * L, Aa[e]); } perm(d, ei, ej); const R* c = &Cs[(size_t)d * 16 * L];
      const R *h0 = h[0], *h1 = h[1], *h2 = h[2], *h3 = h[3], *A0 = Aa[0], *A1 = Aa[1], *A2 = Aa[2], *A3 = Aa[3]; R y = 0;
      #pragma omp simd reduction(+ : y)
      for (int i = 0; i < L_; i++) { const R g0 = u0[i], g1 = u1[i], g2 = u2[i], g3 = u3[i], ni = g0 + g3, zi = g0 - g3, xi = ei[i] * (g2 + g1), yi = ei[i] * (g2 - g1), nj = h0[i] + h3[i], zj = h0[i] - h3[i], xj = ej[i] * (h2[i] + h1[i]), yj = ej[i] * (h2[i] - h1[i]), ee = ei[i] * ej[i], p0 = A0[i] * b0[i], p1 = A1[i] * b2[i], p2 = A2[i] * b1[i], p3 = A3[i] * b3[i], q0 = A3[i] * b0[i], q1 = A2[i] * b2[i], q2 = A1[i] * b1[i], q3 = A0[i] * b3[i];
        y += c[i] * (ni * nj - (p0 + p1 + p2 + p3)) + c[L_ + i] * (zi * zj - (p0 - p1 - p2 + p3)) + c[2 * L_ + i] * (xi * xj - ee * (q0 + q1 + q2 + q3)) + c[3 * L_ + i] * (-yi * yj - ee * (q0 - q1 - q2 + q3)) + c[4 * L_ + i] * (ni * xj - ej[i] * (A1[i] * b0[i] + A0[i] * b2[i] + A3[i] * b1[i] + A2[i] * b3[i])) + c[5 * L_ + i] * (ni * zj - (p0 - p1 + p2 - p3)) + c[6 * L_ + i] * ni + c[7 * L_ + i] * xi + c[8 * L_ + i] * zi; }
      z += y; if (!d) continue; y = 0;
      #pragma omp simd reduction(+ : y)
      for (int i = 0; i < L_; i++) y += c[9 * L_ + i] * b0[i] + c[10 * L_ + i] * (b0[i] * u3[i] - u2[i] * b1[i]) + c[11 * L_ + i] * (b0[i] * h3[i] - b2[i] * h1[i]) + c[12 * L_ + i] * b3[i] + c[13 * L_ + i] * (b3[i] * u0[i] - u1[i] * b2[i]) + c[14 * L_ + i] * (b3[i] * h0[i] - b1[i] * h2[i]) + c[15 * L_ + i] * (b0[i] * b3[i] - b2[i] * b1[i]);
      z += y;
    }
    return z;
  }
  template <class T_> void features(const R* G, const int8_t* st, double w, T_* f) const {     // f += w * raw features, (ncl * nsh, 128)
    const int ns = q->ns; const double* E_ = q->eta; auto gl = [&](int d, int e, int i) { return (double)G[(size_t)(4 * d + e) * L + i]; };
    for (int i = 0; i < L; i++) {
      const double g0[4] = {gl(0, 0, i), gl(0, 1, i), gl(0, 2, i), gl(0, 3, i)}, ni = g0[0] + g0[3], zi = g0[0] - g0[3], xi = E_[i] * (g0[2] + g0[1]), yi = E_[i] * (g0[2] - g0[1]); const int si = st[i];
      for (int d = 0; d < ns; d++) {
        const int j = q->nbS[i * ns + d], sj = st[j], k = q->bk[d]; const double B[4] = {gl(d, 0, i), gl(d, 1, i), gl(d, 2, i), gl(d, 3, i)}, h[4] = {gl(0, 0, j), gl(0, 1, j), gl(0, 2, j), gl(0, 3, j)}, Az[4] = {gl(k, 0, j), gl(k, 1, j), gl(k, 2, j), gl(k, 3, j)};
        const double nj = h[0] + h[3], zj = h[0] - h[3], xj = E_[j] * (h[2] + h[1]), yj = E_[j] * (h[2] - h[1]), ee = E_[i] * E_[j], uu = Az[0], ud = Az[1], du = Az[2], dd = Az[3];
        const double c[9] = {ni * nj - (uu * B[0] + ud * B[2] + du * B[1] + dd * B[3]), zi * zj - (uu * B[0] - ud * B[2] - du * B[1] + dd * B[3]), xi * xj - ee * (dd * B[0] + du * B[2] + ud * B[1] + uu * B[3]), -yi * yj - ee * (dd * B[0] - du * B[2] - ud * B[1] + uu * B[3]), ni * xj - E_[j] * (ud * B[0] + uu * B[2] + dd * B[1] + du * B[3]), ni * zj - (uu * B[0] - ud * B[2] + du * B[1] - dd * B[3]), ni, xi, zi};
        T_* o = f + (size_t)(q->ycl[i] * q->nsh + q->shS[d]) * NTOT; const int ev = EV[si][sj], as = AS[si][sj], od = OD[si][sj]; const double os = OS[si][sj] * w;
        for (int e = 0; e < 9; e++) o[OF[e] + (e < 4 ? ev : (e == 5 || e == 8) ? od : as)] += (e == 5 || e == 8 ? os : w) * c[e];
        if (d) { for (int t = 0; t < 2; t++) { int u = t, v = 1 - t; const int tt = t ? FL[si] * 4 + FL[sj] : si * 4 + sj; const double hp = B[3 * u]; o[70 + tt] += w * hp; o[86 + tt] += w * (hp * g0[3 * v] - g0[2 * v + u] * B[2 * u + v]); o[102 + tt] += w * (hp * h[3 * v] - B[2 * v + u] * h[2 * u + v]); } o[118 + as] += w * (B[0] * B[3] - B[2] * B[1]); }
      }
    }
  }
  bool refresh() {
    if (!B0::refresh()) return false; auto &Rg = wk1, &bT = wk2, &Eg = wk3; Rg.assign((size_t)N * C, 0); Eg.assign((size_t)C * C, 0); bT.resize((size_t)C * N);
    for (int c = 0; c < C; c++) for (int e = 0; e < 6; e++) { double x = E[(size_t)c * 6 + e]; if (x == 0) continue; const double* p = q->g + (size_t)m->tg[c * 6 + e] * C; double* o = &Eg[(size_t)c * C]; for (int z = 0; z < C; z++) o[z] += x * p[z]; }
    for (int k = 0; k < N; k++) { int c = at[k], t = c / L, i = c - t * L, pr = s[i] == 3; for (int d = 0; d < KB; d++) { int j = m->nbB[i * KB + d]; double x = this->bel(d, pr, this->st(s[j], t)); if (x == 0) continue; double* o = &Rg[(size_t)k * C]; const double* p = &Eg[(size_t)(t * L + j) * C]; for (int z = 0; z < C; z++) o[z] += x * p[z]; } }
    gemm(0, 0, C, N, N, 1.0, q->bPhi, N, this->M.data(), N, 0.0, bT.data(), N); for (int c = 0; c < C; c++) for (int k = 0; k < N; k++) bTr[(size_t)k * C + c] = (R)bT[(size_t)c * N + k];
    std::vector<double>&T0 = this->W2, &G = Eg; gemm(0, 0, C, C, N, 1.0, T0.data(), N, Rg.data(), C, 0.0, G.data(), C); for (size_t z = 0; z < G.size(); z++) Q[z] = (R)(q->g[z] - G[z]);
    for (int i = 0; i < L; i++) for (int d = 0; d < q->ns; d++) { int j = q->nbS[i * q->ns + d]; for (int e = 0; e < 4; e++) { double v = 0; const double* t = &bT[(size_t)((e >> 1) * L + j) * N]; const int c = (e & 1) * L + i; for (int k = 0; k < N; k++) v += t[k] * Rg[(size_t)k * C + c]; Gl[(size_t)(4 * d + e) * L + i] = (R)v; } }
    if (cft.size()) { for (int i = 0; i < L; i++) for (int d = 0; d < q->ns; d++) setc(i, d); cs = contract(Gl.data()); } return true;
  }
  static void axpy(int n, R f, const R* __restrict x, R* __restrict y) {
    #pragma omp simd
    for (int z = 0; z < n; z++) y[z] += f * x[z]; }
  void cache() {
    B0::cache(); bG.assign((size_t)C * C, 0); EQ.assign((size_t)C * C, 0);
    for (int k = 0; k < N; k++) { int c = at[k], t = c / L, i = c - t * L, pr = s[i] == 3; for (int d = 0; d < KB; d++) { int j = m->nbB[i * KB + d]; double x = this->bel(d, pr, this->st(s[j], t)); if (x != 0) axpy(C, (R)x, &bTr[(size_t)k * C], &bG[(size_t)(t * L + j) * C]); } }
    for (int c = 0; c < C; c++) for (int e = 0; e < 6; e++) if (E[(size_t)c * 6 + e] != 0) axpy(C, (R)E[(size_t)c * 6 + e], &Q[(size_t)m->tg[c * 6 + e] * C], &EQ[(size_t)c * C]);
  }
  // Gl at the proposed configuration (into Gn); right after prepare()
  void local() {
    n = nA + nC + nR; std::fill(X.begin(), X.begin() + (size_t)n * C, (R)0); std::fill(Y.begin(), Y.begin() + (size_t)n * C, (R)0);
    for (int z = 0; z < n; z++) { R* o = &X[(size_t)z * C]; if (cached && z < nA) memcpy(o, &bG[(size_t)A[z] * C], sizeof(R) * C); for (int l = 0; l < un[z]; l++) axpy(C, (R)ul[z][l].second, &bTr[(size_t)kl[ul[z][l].first] * C], o); }
    // a moved row leaves its old row behind: -(old row) shows up only in V T U, since (old row) Q = 0
    for (int z = 0; z < nA; z++) for (int e = 0; e < 6; e++) if (dE[z][e] != 0) axpy(C, (R)dE[z][e], &Q[(size_t)m->tg[A[z] * 6 + e] * C], &Y[(size_t)z * C]);
    auto rowEQ = [&](int c, double x, R* o) { if (cached) axpy(C, (R)x, &EQ[(size_t)c * C], o); else for (int e = 0; e < 6; e++) { double v = x * E[(size_t)c * 6 + e]; if (v != 0) axpy(C, (R)v, &Q[(size_t)m->tg[c * 6 + e] * C], o); } };
    for (int z = 0; z < nC; z++) rowEQ(Cc[z], 1.0, &Y[(size_t)(nA + z) * C]);
    for (int z = 0; z < nR; z++) { int o = Rn[z] / L * L, nd = mv[z] ? KB : 5; for (int d = 0; d < nd; d++) if (rowB[z][d] != 0) rowEQ(o + m->nbB[(size_t)(Rn[z] - o) * KB + d], rowB[z][d], &Y[(size_t)(nA + nC + z) * C]); }
    double Z[RM * RM]; memcpy(Z, S, sizeof(double) * n * n);    // Y <- S^-1 V Q
    for (int k = 0; k < n; k++) {
      int p = k; for (int x = k + 1; x < n; x++) if (fabs(Z[x * n + k]) > fabs(Z[p * n + k])) p = x;
      if (p != k) { for (int y = 0; y < n; y++) std::swap(Z[k * n + y], Z[p * n + y]); R *u = &Y[(size_t)k * C], *v = &Y[(size_t)p * C]; for (int y = 0; y < C; y++) std::swap(u[y], v[y]); }
      double id = 1 / Z[k * n + k]; for (int x = k + 1; x < n; x++) { double f = Z[x * n + k] * id; if (f == 0) continue; for (int y = k + 1; y < n; y++) Z[x * n + y] -= f * Z[k * n + y]; axpy(C, (R)-f, &Y[(size_t)k * C], &Y[(size_t)x * C]); }
    }
    for (int k = n - 1; k >= 0; k--) { R* u = &Y[(size_t)k * C]; for (int y = k + 1; y < n; y++) if (Z[k * n + y] != 0) axpy(C, (R)-Z[k * n + y], &Y[(size_t)y * C], u); const R id = (R)(1 / Z[k * n + k]); for (int y = 0; y < C; y++) u[y] *= id; }
    memcpy(Gn.data(), Gl.data(), sizeof(R) * Gl.size()); R* p = pm.data(); const int L_ = L;
    for (int z = 0; z < n; z++) { const R *y0 = &Y[(size_t)z * C], *y1 = y0 + L; for (int d = 0; d < q->ns; d++) for (int c = 0; c < 2; c++) { perm(d, &X[(size_t)z * C + c * L], p); R *__restrict o0 = &Gn[(size_t)(4 * d + 2 * c) * L], *__restrict o1 = o0 + L;
      #pragma omp simd
      for (int i = 0; i < L_; i++) { o0[i] += p[i] * y0[i]; o1[i] += p[i] * y1[i]; } } }
  }
  double factor() { local(); const int oa = s[a], ob = s[b]; s[a] = na; s[b] = nb_; patch(); csn = contract(Gn.data()); s[a] = oa; s[b] = ob; patch(); return (c0 + csn) / (c0 + cs); }
  void accept() {                                             // right after factor()
    const int nn_ = n; B0::accept(); gemm(1, 0, N, C, nn_, (R)-1, X_.data(), N, X.data(), C, (R)1, bTr.data(), C); gemm(0, 0, C, C, nn_, (R)-1, gu.data(), nn_, Y.data(), C, (R)1, Q.data(), C); Gl.swap(Gn); cs = csn; patch();
  }
  double logpsi() const { return B0::logpsi() + log(fabs(c0 + cs)); }
  long nf = 0;
  void sweep(double pswap, double pany) {
    for (int z = 0; z < L; z++) {
      double c = r.uni(); int i = r.below(L), j, x, y;
      if (c < pswap + pany) { j = c < pswap ? m->nn[4 * i + r.below(4)] : (i + 1 + r.below(L - 1)) % L; x = s[j]; y = s[i]; if (x == y) continue; }
      else { j = m->nn[4 * i + r.below(4)]; int bit = 1 + r.below(2); if (!((s[i] ^ s[j]) & bit)) continue; x = s[i] ^ bit; y = s[j] ^ bit; }
      this->prop++; double v = this->prepare(i, j, x, y); if (!(r.uni() < v * v)) continue; nf++; v = factor(); if (r.uni() < v * v) { accept(); this->acc++; }
    }
  }
  template <class F> double connected(F&& f) {                // sum of H(x, x') psi0(x') / psi0(x) times f, x' != x
    double e = 0; for (int w = 0; w < (m->t2 != 0 ? 2 : 1); w++) { const double t = w ? m->t2 : 1.0; const int* nb = w ? m->nd : m->nn; for (int i = 0; i < L; i++) for (int d = 0; d < 4; d++) { int j = nb[4 * i + d]; for (int bit = 1; bit <= 2; bit++) if ((s[i] & bit) && !(s[j] & bit)) { double v = -t * this->prepare(i, j, s[i] ^ bit, s[j] ^ bit); if (v != 0) e += f(v); } } } return e; }
  double diagonal() const { double e = 0; for (int i = 0; i < L; i++) if (s[i] == 3) e += m->U; return e; }
  double eloc() { cache(); double e = diagonal() + connected([&](double v) { return v * factor(); }); cached = false; return e; }
};
template <class R> static int rrun_(const Pars* p, const RPars* q, const double* coef, double c0, int nc, int8_t* conf, uint64_t* rng, int burn, int ns, int thin, double pswap, double pany, int every, int8_t* oc, double* oe, double* ol, double* info) {
  Model m; *(Pars*)&m = *p; m.prep(); tables(); scipy_openblas_set_num_threads64_(1); int L = m.L, bad = 0; double worst = 0; long A = 0, P = 0, F = 0;
  #pragma omp parallel reduction(+ : bad, A, P, F) reduction(max : worst)
  { RChain<R> c; c.init(&m, q, coef, c0);
    #pragma omp for schedule(dynamic, 1)
    for (int z = 0; z < nc; z++) {
      memcpy(c.s.data(), conf + (size_t)z * L, L); memcpy(c.r.s, rng + 4 * z, 32); c.acc = c.prop = c.nf = 0; if (!c.refresh()) { bad++; continue; }
      int t = 0; auto step = [&]() { c.sweep(pswap, pany); if (++t % every == 0) { double o = c.logpsi(); if (!c.refresh()) { bad++; return; } worst = std::max(worst, fabs(o - c.logpsi())); } };
      for (int y = 0; y < burn; y++) step();
      for (int y = 0; y < ns; y++) { for (int k = 0; k < thin; k++) step(); size_t o = (size_t)y * nc + z; if (oc) memcpy(oc + o * L, c.s.data(), L); if (oe) oe[o] = c.eloc(); if (ol) ol[o] = c.logpsi(); }
      memcpy(conf + (size_t)z * L, c.s.data(), L); memcpy(rng + 4 * z, c.r.s, 32); A += c.acc; P += c.prop; F += c.nf;
    } }
  info[0] = P ? (double)A / P : 0; info[1] = worst; info[2] = bad; info[3] = P ? (double)F / P : 0; return bad;
}
extern "C" {
int rrun(int single, const Pars* p, const RPars* q, const double* coef, double c0, int nc, int8_t* conf, uint64_t* rng, int burn, int ns, int thin, double pswap, double pany, int every, int8_t* oc, double* oe, double* ol, double* info) {
  return single ? rrun_<float>(p, q, coef, c0, nc, conf, rng, burn, ns, thin, pswap, pany, every, oc, oe, ol, info) : rrun_<double>(p, q, coef, c0, nc, conf, rng, burn, ns, thin, pswap, pany, every, oc, oe, ol, info); }
// raw features f at x; fh = sum over x' (x included) of H(x, x') psi0(x') / psi0(x) f(x'); e: local energy of psi0. lab (raw) -> K classes, sums over a class are returned (lab < 0: dropped)
int rfeat(const Pars* p, const RPars* q, int n, const int8_t* conf, int K, const int* lab, float* f0, float* fh, double* e0, double* ol) {
  Model m; *(Pars*)&m = *p; m.prep(); tables(); scipy_openblas_set_num_threads64_(1); int L = m.L, bad = 0; const size_t P = (size_t)q->ncl * q->nsh * NTOT;
  #pragma omp parallel reduction(+ : bad)
  { RChain<double> c; c.init(&m, q, nullptr, 1); std::vector<double> f(P), h(P), g(K + 1);
    #pragma omp for schedule(dynamic, 1)
    for (int z = 0; z < n; z++) {
      memcpy(c.s.data(), conf + (size_t)z * L, L); if (!c.refresh()) { bad++; e0[z] = NAN; continue; }
      std::fill(f.begin(), f.end(), 0.0); std::fill(h.begin(), h.end(), 0.0); c.features(c.Gl.data(), c.s.data(), 1.0, f.data()); ol[z] = c.B0::logpsi(); const double U = c.diagonal(); for (size_t k = 0; k < P; k++) h[k] = U * f[k]; c.cache();
      e0[z] = U + c.connected([&](double v) { c.local(); int8_t* s = c.s.data(); const int oa = s[c.a], ob = s[c.b]; s[c.a] = c.na; s[c.b] = c.nb_; c.features(c.Gn.data(), s, v, h.data()); s[c.a] = oa; s[c.b] = ob; return v; }); c.cached = false;
      for (int w = 0; w < 2; w++) { std::fill(g.begin(), g.end(), 0.0); const double* x = w ? h.data() : f.data(); for (size_t k = 0; k < P; k++) g[lab[k] + 1] += x[k]; float* o = (w ? fh : f0) + (size_t)z * K; for (int k = 0; k < K; k++) o[k] = (float)g[k + 1]; }
    } }
  return bad; }
}
