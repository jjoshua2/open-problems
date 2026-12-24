// Two-body response on the conditioned propagator state of cbf.cpp:  psi(x) = J(x) det[R(x) Phi] a(x),  R = P_x B(x) E(x).
//   a = c0 + c . f(x) (soft = 0). The sum c0 - 1 + c . f = sum_i t_i runs over the sites; on a long cell many small t_i add up and 1 + sum t is a poor stand-in for a product. With soft = w > 0:
//   a = exp(sum_i s_i) (1 + sum_i (t_i - s_i)),  s = t / (1 + (t / w)^2):  small terms multiply, large ones, which grow like 1 / psi0 next to a zero of psi0, stay linear, so psi stays finite.
//   soft = -(n + w / 10): blocks of rows along y with T_b = sum_{i in b} t_i, a = prod_b (1 + u_b) (1 + sum_b (T_b - u_b)), u = T / (1 + (T / w)^2). (Without the cut w the product grows like 1 / psi0^2 and fails.)
//   G = (b Phi) (R Phi)^-1 (R g) = <c~+_a c~_b>, smoothed by g on the annihilation side and b on the creation side;  f = Wick products of G on a site or a bond, sorted by the
//   states of the two sites in x and the place in the stripe. Channels and tables are those of loc.cpp (N-04, two-body response), partner sites and hoppings are general here.
// Where det[R Phi] vanishes to rounding (an entry of G above 1e7: configurations with exact symmetry, mostly) the bracket can't be computed and psi is defined as zero. Without this, chains from random starts get stuck there.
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
struct RPars { const double *g, *bPhi, *eta; int ns, ncl, nsh; const int *nbS, *shS, *bk, *ycl, *dxy; int ly; double soft; };   // g (2L,2L; diagonal in spin), bPhi (2L,N), eta (L); nbS (L,ns) partner sites, shS (ns) table, bk (ns) slot of the reverse displacement, ycl (L) class of a site, dxy (ns,2) displacements, ly column length
struct Seg { int i, n, off; };
template <class R> struct RChain : Chain<R> {
  typedef Chain<R> B0; using B0::m; using B0::L; using B0::N; using B0::C; using B0::KB; using B0::s; using B0::E; using B0::nA; using B0::nC; using B0::nR; using B0::A; using B0::Cc; using B0::Rk; using B0::Rn; using B0::mv; using B0::rowB; using B0::dE; using B0::ul; using B0::un; using B0::kl; using B0::nk; using B0::S; using B0::a; using B0::b; using B0::na; using B0::nb_; using B0::cached; using B0::at; using B0::gu; using B0::X_; using B0::r;
  const RPars* q; std::vector<double> cft; double c0, av, an; std::vector<double> ts; std::vector<R> bTr, Q, Gl, Gn, X, Y, bG, EQ, RQ, Cs, pm; std::vector<std::vector<Seg>> sg; std::vector<double> wk1, wk2, wk3; int n;
  void init(const Model* m_, const RPars* q_, const double* coef, double c0_) {
    B0::init(m_); q = q_; c0 = c0_; tables(); const int ns = q->ns; bTr.resize((size_t)N * C); Q.resize((size_t)C * C); Gl.resize((size_t)4 * L * ns); Gn = Gl; X.resize((size_t)RM * C); Y = X; Y.resize(X.size() + 64); X.resize(X.size() + 64); Cs.assign((size_t)16 * ns * L, 0); pm.resize((size_t)8 * L); sg.assign(ns, {});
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
  double bracket(double* w = nullptr) const {                  // a from the site sums ts; w: d log a / d t_i
    const double m0 = (c0 - 1) / L, f = q->soft != 0 ? 1 / (q->soft * q->soft) : 0; double S1 = 0, D = 0; if (f == 0) { for (int i = 0; i < L; i++) D += ts[i]; if (w) for (int i = 0; i < L; i++) w[i] = 1 / (c0 + D); return c0 + D; }
    if (q->soft < 0) {
      const int nb = (int)floor(-q->soft + 1e-9), H = q->ly / nb; const double c2 = 10 * (-q->soft - nb), g = 1 / (c2 * c2); double T[64], p = 1; for (int k = 0; k < nb; k++) T[k] = 0; for (int i = 0; i < L; i++) T[i % q->ly / H] += ts[i] + m0;
      for (int k = 0; k < nb; k++) { const double u = T[k] / (1 + g * T[k] * T[k]); p *= 1 + u; D += T[k] - u; }
      if (w) { for (int k = 0; k < nb; k++) { const double v = g * T[k] * T[k], u = T[k] / (1 + v), d = (1 - v) / ((1 + v) * (1 + v)); T[k] = d / (1 + u) + (1 - d) / (1 + D); } for (int i = 0; i < L; i++) w[i] = T[i % q->ly / H]; }
      return p * (1 + D);
    }
    for (int i = 0; i < L; i++) { const double t = ts[i] + m0, u = t / (1 + f * t * t); S1 += u; D += t - u; }
    if (w) for (int i = 0; i < L; i++) { const double t = ts[i] + m0, u = f * t * t, d = (1 - u) / ((1 + u) * (1 + u)); w[i] = d + (1 - d) / (1 + D); }
    return exp(S1) * (1 + D); }
  double contract(const R* G) {
    { R big = 0; const int n4 = 4 * L * q->ns;
      #pragma omp simd reduction(max : big)
      for (int i = 0; i < n4; i++) big = std::max(big, std::fabs(G[i])); if (!(big < (R)1e7)) { ts.assign(L, 0); return 0; } }
    const double* e_ = q->eta; const int L_ = L; R *h[4], *Aa[4]; for (int e = 0; e < 4; e++) { h[e] = &pm[(size_t)e * L]; Aa[e] = &pm[(size_t)(4 + e) * L]; } const R *u0 = G, *u1 = G + L, *u2 = G + 2 * L, *u3 = G + 3 * L;
    static thread_local std::vector<R> ev, ew, yv; yv.assign(L, 0); R* __restrict yy = yv.data(); ev.assign(e_, e_ + L); ew.resize(L); const R* ei = ev.data(); R* ej = ew.data();
    for (int d = 0; d < q->ns; d++) {
      const R *b0 = G + (size_t)(d * 4) * L, *b1 = b0 + L, *b2 = b1 + L, *b3 = b2 + L; for (int e = 0; e < 4; e++) { perm(d, G + (size_t)e * L, h[e]); perm(d, G + (size_t)(q->bk[d] * 4 + e) * L, Aa[e]); } perm(d, ei, ej); const R* c = &Cs[(size_t)d * 16 * L];
      const R *h0 = h[0], *h1 = h[1], *h2 = h[2], *h3 = h[3], *A0 = Aa[0], *A1 = Aa[1], *A2 = Aa[2], *A3 = Aa[3];
      #pragma omp simd
      for (int i = 0; i < L_; i++) { const R g0 = u0[i], g1 = u1[i], g2 = u2[i], g3 = u3[i], ni = g0 + g3, zi = g0 - g3, xi = ei[i] * (g2 + g1), yi = ei[i] * (g2 - g1), nj = h0[i] + h3[i], zj = h0[i] - h3[i], xj = ej[i] * (h2[i] + h1[i]), yj = ej[i] * (h2[i] - h1[i]), ee = ei[i] * ej[i], p0 = A0[i] * b0[i], p1 = A1[i] * b2[i], p2 = A2[i] * b1[i], p3 = A3[i] * b3[i], q0 = A3[i] * b0[i], q1 = A2[i] * b2[i], q2 = A1[i] * b1[i], q3 = A0[i] * b3[i];
        yy[i] += c[i] * (ni * nj - (p0 + p1 + p2 + p3)) + c[L_ + i] * (zi * zj - (p0 - p1 - p2 + p3)) + c[2 * L_ + i] * (xi * xj - ee * (q0 + q1 + q2 + q3)) + c[3 * L_ + i] * (-yi * yj - ee * (q0 - q1 - q2 + q3)) + c[4 * L_ + i] * (ni * xj - ej[i] * (A1[i] * b0[i] + A0[i] * b2[i] + A3[i] * b1[i] + A2[i] * b3[i])) + c[5 * L_ + i] * (ni * zj - (p0 - p1 + p2 - p3)) + c[6 * L_ + i] * ni + c[7 * L_ + i] * xi + c[8 * L_ + i] * zi; }
      if (!d) continue;
      #pragma omp simd
      for (int i = 0; i < L_; i++) yy[i] += c[9 * L_ + i] * b0[i] + c[10 * L_ + i] * (b0[i] * u3[i] - u2[i] * b1[i]) + c[11 * L_ + i] * (b0[i] * h3[i] - b2[i] * h1[i]) + c[12 * L_ + i] * b3[i] + c[13 * L_ + i] * (b3[i] * u0[i] - u1[i] * b2[i]) + c[14 * L_ + i] * (b3[i] * h0[i] - b1[i] * h2[i]) + c[15 * L_ + i] * (b0[i] * b3[i] - b2[i] * b1[i]);
    }
    ts.resize(L); for (int i = 0; i < L; i++) ts[i] = yv[i]; return bracket();
  }
  template <class T_> void features(const R* G, const int8_t* st, double w_, T_* f, const double* wt = nullptr) const {     // f += w * raw features, (ncl * nsh, 128)
    const int ns = q->ns; const double* E_ = q->eta; auto gl = [&](int d, int e, int i) { return (double)G[(size_t)(4 * d + e) * L + i]; };
    for (int i = 0; i < L; i++) {
      const double w = wt ? w_ * wt[i] : w_, g0[4] = {gl(0, 0, i), gl(0, 1, i), gl(0, 2, i), gl(0, 3, i)}, ni = g0[0] + g0[3], zi = g0[0] - g0[3], xi = E_[i] * (g0[2] + g0[1]), yi = E_[i] * (g0[2] - g0[1]); const int si = st[i];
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
  bool refresh(bool light = false) {                         // light: only what the value needs, no moves from here
    if (!B0::refresh()) return false; auto &Rg = wk1, &bT = wk2, &Eg = wk3; Rg.assign((size_t)N * C, 0); Eg.assign((size_t)C * C, 0); bT.resize((size_t)C * N);
    for (int c = 0; c < C; c++) for (int e = 0; e < 6; e++) { double x = E[(size_t)c * 6 + e]; if (x == 0) continue; const double* p = q->g + (size_t)m->tg[c * 6 + e] * C; double* o = &Eg[(size_t)c * C]; for (int z = 0; z < C; z++) o[z] += x * p[z]; }
    for (int k = 0; k < N; k++) { int c = at[k], t = c / L, i = c - t * L, pr = s[i] == 3, id[128]; double f[128]; for (int d = 0; d < KB; d++) { int j = m->nbB[i * KB + d]; f[d] = this->bel(d, pr, this->st(s[j], t)); id[d] = t * L + j; } mix(C, KB, Eg.data(), C, id, f, &Rg[(size_t)k * C]); }
    gemm(0, 0, C, N, N, 1.0, q->bPhi, N, this->M.data(), N, 0.0, bT.data(), N); for (int c = 0; c < C; c++) for (int k = 0; k < N; k++) bTr[(size_t)k * C + c] = (R)bT[(size_t)c * N + k];
    if (!light) { std::vector<double>&T0 = this->W2, &G = Eg; gemm(0, 0, C, C, N, 1.0, T0.data(), N, Rg.data(), C, 0.0, G.data(), C); for (size_t z = 0; z < G.size(); z++) Q[z] = (R)(q->g[z] - G[z]); }
    auto& Rt = this->W; Rt.resize((size_t)C * N); for (int c0 = 0; c0 < C; c0 += 16) for (int k = 0; k < N; k++) for (int c = c0; c < std::min(C, c0 + 16); c++) Rt[(size_t)c * N + k] = Rg[(size_t)k * C + c];
    for (int i = 0; i < L; i++) for (int d = 0; d < q->ns; d++) { int j = q->nbS[i * q->ns + d]; for (int e = 0; e < 4; e++) { double v = 0; const double *t = &bT[(size_t)((e >> 1) * L + j) * N], *u = &Rt[(size_t)((e & 1) * L + i) * N];
      #pragma omp simd reduction(+ : v)
      for (int k = 0; k < N; k++) v += t[k] * u[k];
      Gl[(size_t)(4 * d + e) * L + i] = (R)v; } }
    if (cft.size()) { for (int i = 0; i < L; i++) for (int d = 0; d < q->ns; d++) setc(i, d); av = contract(Gl.data()); } return true;
  }
  static void axpy(int n, R f, const R* __restrict x, R* __restrict y) {
    #pragma omp simd
    for (int z = 0; z < n; z++) y[z] += f * x[z]; }
  void cache() {
    // RQ: the row an electron would have on each empty spin orbital, other electrons as they are
    B0::cache(); bG.resize((size_t)C * C); EQ.resize((size_t)C * C); RQ.resize((size_t)C * C); R f[128]; auto &on1 = this->on1, &onk = this->onk; auto& onf = this->onf; std::vector<int> r1(C + 1, 0), rk; std::vector<R> rf;
    for (int c = 0; c < C; c++) { const int t = c / L, i = c - t * L; if (!(s[i] >> t & 1)) { const int pr = s[i] >> (1 - t) & 1; for (int d = 0; d < KB; d++) { int j = m->nbB[i * KB + d]; double x = this->bel(d, pr, this->st(s[j], t)); if (x != 0) { rk.push_back(t * L + j); rf.push_back((R)x); } } } r1[c + 1] = (int)rk.size(); }
    for (int q = 0; q < C; q += this->BL) { const int w = std::min((int)this->BL, C - q);
      for (int c = 0; c < C; c++) for (R* z : {&bG[(size_t)c * C + q], &EQ[(size_t)c * C + q], &RQ[(size_t)c * C + q]}) std::fill(z, z + w, (R)0);
      for (int y = 0; y < C; y++) mix(w, on1[y + 1] - on1[y], bTr.data() + q, C, &onk[on1[y]], &onf[on1[y]], &bG[(size_t)y * C + q]);
      for (int c = 0; c < C; c++) { for (int e = 0; e < 6; e++) f[e] = (R)E[(size_t)c * 6 + e]; mix(w, 6, Q.data() + q, C, &m->tg[c * 6], f, &EQ[(size_t)c * C + q]); }
      for (int c = 0; c < C; c++) if (r1[c + 1] > r1[c]) mix(w, r1[c + 1] - r1[c], EQ.data() + q, C, &rk[r1[c]], &rf[r1[c]], &RQ[(size_t)c * C + q]); }
  }
  // Gl at the proposed configuration (into Gn); right after prepare()
  void local() {
    int id[512]; R f[512]; n = nA + nC + nR; std::fill(X.begin(), X.begin() + (size_t)n * C, (R)0); std::fill(Y.begin(), Y.begin() + (size_t)n * C, (R)0);
    for (int z = 0; z < n; z++) { R* o = &X[(size_t)z * C]; if (cached && z < nA) memcpy(o, &bG[(size_t)A[z] * C], sizeof(R) * C); for (int l = 0; l < un[z]; l++) { id[l] = kl[ul[z][l].first]; f[l] = (R)ul[z][l].second; } mix(C, un[z], bTr.data(), C, id, f, o); }
    // a moved row leaves its old row behind: -(old row) shows up only in V T U, since (old row) Q = 0
    for (int z = 0; z < nA; z++) { int k = 0; for (int e = 0; e < 6; e++) if (dE[z][e] != 0) { id[k] = m->tg[A[z] * 6 + e]; f[k++] = (R)dE[z][e]; } mix(C, k, Q.data(), C, id, f, &Y[(size_t)z * C]); }
    auto rowEQ = [&](int c, double x, R* o) { if (cached) axpy(C, (R)x, &EQ[(size_t)c * C], o); else { for (int e = 0; e < 6; e++) f[e] = (R)(x * E[(size_t)c * 6 + e]); mix(C, 6, Q.data(), C, &m->tg[c * 6], f, o); } };
    for (int z = 0; z < nC; z++) rowEQ(Cc[z], 1.0, &Y[(size_t)(nA + z) * C]);
    for (int z = 0; z < nR; z++) { if (cached && mv[z] && (((Rn[z] % L == a ? na : nb_) == 3) == (s[Rn[z] % L] >> (1 - Rn[z] / L) & 1))) { R* y = &Y[(size_t)(nA + nC + z) * C]; memcpy(y, &RQ[(size_t)Rn[z] * C], sizeof(R) * C); const int t = Rn[z] / L, i = Rn[z] - t * L, pr = s[i] >> (1 - t) & 1; for (int w = 0; w < 2; w++) { const int j = w ? b : a, k = this->slot[(size_t)i * L + j]; if (k < 0) continue; double x = rowB[z][k] - this->bel(k, pr, this->st(s[j], t)); if (x != 0) axpy(C, (R)x, &EQ[(size_t)(t * L + j) * C], y); } continue; }
      const int o = Rn[z] / L * L, nd = mv[z] ? KB : 5; R* y = &Y[(size_t)(nA + nC + z) * C]; const int* t = m->nbB + (size_t)(Rn[z] - o) * KB;
      if (cached) { int k = 0; for (int d = 0; d < nd; d++) if (rowB[z][d] != 0) { id[k] = o + t[d]; f[k++] = (R)rowB[z][d]; } mix(C, k, EQ.data(), C, id, f, y); continue; }
      int nt = 0; auto &cf = this->cf; auto &on = this->on; int* tl = this->tl;      // first gather what multiplies each row of Q
      for (int d = 0; d < nd; d++) { double x = rowB[z][d]; if (x == 0) continue; int c = o + t[d]; const double* e = &E[(size_t)c * 6]; const int* g = &m->tg[c * 6]; for (int k = 0; k < 6; k++) { double v = x * e[k]; if (v == 0) continue; if (!on[g[k]]) { on[g[k]] = 1; tl[nt++] = g[k]; } cf[g[k]] += v; } }
      for (int k = 0; k < nt; k++) { f[k] = (R)cf[tl[k]]; cf[tl[k]] = 0; on[tl[k]] = 0; } mix(C, nt, Q.data(), C, tl, f, y);
    }
    double Z[RM * RM]; R Zr[RM * RM]; memcpy(Z, S, sizeof(double) * n * n);    // Y <- S^-1 Y by LU (an explicit inverse spoils the cancellations next to a zero of psi0)
    for (int k = 0; k < n; k++) {
      int p = k; for (int x = k + 1; x < n; x++) if (fabs(Z[x * n + k]) > fabs(Z[p * n + k])) p = x;
      if (p != k) { for (int y = 0; y < n; y++) std::swap(Z[k * n + y], Z[p * n + y]); std::swap_ranges(&Y[(size_t)k * C], &Y[(size_t)k * C] + C, &Y[(size_t)p * C]); }
      double id = 1 / Z[k * n + k]; for (int x = k + 1; x < n; x++) { double f = Z[x * n + k] *= id; if (f != 0) for (int y = k + 1; y < n; y++) Z[x * n + y] -= f * Z[k * n + y]; }
    }
    for (int k = 0; k < n * n; k++) Zr[k] = (R)Z[k]; for (int k = 0; k < n; k++) Zr[k * n + k] = (R)(1 / Z[k * n + k]);
    const int W_ = 64 / sizeof(R), T = 8 * W_; typedef R VT __attribute__((vector_size(64), aligned(sizeof(R)), may_alias)); alignas(64) R tl_[RM * 8 * 64 / sizeof(R)];
    for (int c = 0; c < C; c += T) {                          // both triangular solves on a few columns at a time
      const int w = std::min(T, C - c); for (int k = 0; k < n; k++) { memcpy(tl_ + k * T, &Y[(size_t)k * C + c], sizeof(R) * w); for (int y = w; y < T; y++) tl_[k * T + y] = 0; } VT* t = (VT*)tl_;
      auto sub = [&](int x, int k0, int k1, R g) { VT *o = t + 8 * x, a0 = o[0], a1 = o[1], a2 = o[2], a3 = o[3], a4 = o[4], a5 = o[5], a6 = o[6], a7 = o[7];
        for (int k = k0; k < k1; k++) { const R h = Zr[x * n + k]; const VT* v = t + 8 * k; a0 -= h * v[0]; a1 -= h * v[1]; a2 -= h * v[2]; a3 -= h * v[3]; a4 -= h * v[4]; a5 -= h * v[5]; a6 -= h * v[6]; a7 -= h * v[7]; }
        o[0] = g * a0; o[1] = g * a1; o[2] = g * a2; o[3] = g * a3; o[4] = g * a4; o[5] = g * a5; o[6] = g * a6; o[7] = g * a7; };
      for (int x = 1; x < n; x++) sub(x, 0, x, 1);
      for (int x = n - 1; x >= 0; x--) sub(x, x + 1, n, Zr[x * n + x]);
      for (int k = 0; k < n; k++) memcpy(&Y[(size_t)k * C + c], tl_ + k * T, sizeof(R) * w);
    }
    // Gn = Gl + X^T Y on the kept bonds. X is copied with a border of one site all round (and room to read past it), so that every partner is at a fixed offset; 2 W sites of one column of the lattice at a time
    const int ly = q->ly, lx = L / ly, H = 2 * W_, LY = ly + 2 + H, SP = (lx + 2) * LY, SX = 2 * SP; if (XP.size() < (size_t)RM * SX) XP.resize((size_t)RM * SX);
    for (int z = 0; z < n; z++) for (int t = 0; t < 2; t++) for (int x = -1; x <= lx; x++) { const R* u = &X[(size_t)z * C + t * L + ((x + lx) % lx) * ly]; R* p = &XP[(size_t)z * SX + t * SP + (x + 1) * LY]; p[0] = u[ly - 1]; memcpy(p + 1, u, sizeof(R) * ly); p[ly + 1] = u[0]; }
    for (int x = 0; x < lx; x++) for (int i0 = 0; i0 < ly; i0 += H) {
      const int k = std::min(H, ly - i0), at_ = x * ly + i0;
      for (int d = 0; d < q->ns; d++) {
        const R *u = &XP[(size_t)(x + 1 + q->dxy[2 * d]) * LY + 1 + i0 + q->dxy[2 * d + 1]], *v = &Y[at_]; VT a0{}, a1{}, a2{}, a3{}, a4{}, a5{}, a6{}, a7{};
        for (int z = 0; z < n; z++, u += SX, v += C) { const VT u0 = *(const VT*)u, u1 = *(const VT*)(u + W_), u2 = *(const VT*)(u + SP), u3 = *(const VT*)(u + SP + W_), v0 = *(const VT*)v, v1 = *(const VT*)(v + W_), v2 = *(const VT*)(v + L), v3 = *(const VT*)(v + L + W_);
          a0 += u0 * v0; a1 += u1 * v1; a2 += u0 * v2; a3 += u1 * v3; a4 += u2 * v0; a5 += u3 * v1; a6 += u2 * v2; a7 += u3 * v3; }
        const VT a[8] = {a0, a1, a2, a3, a4, a5, a6, a7};
        for (int e = 0; e < 4; e++) { const R* g = &Gl[(size_t)(4 * d + e) * L + at_]; R* o = &Gn[(size_t)(4 * d + e) * L + at_]; const R* s_ = (const R*)&a[2 * e];
          #pragma omp simd
          for (int y = 0; y < k; y++) o[y] = g[y] + s_[y]; }
      }
    }
  }
  std::vector<R> XP;
  void lend(RChain& o) { B0::lend(o); Gn.swap(o.Gn); X.swap(o.X); Y.swap(o.Y); XP.swap(o.XP); pm.swap(o.pm); bG.swap(o.bG); EQ.swap(o.EQ); RQ.swap(o.RQ); wk1.swap(o.wk1); wk2.swap(o.wk2); wk3.swap(o.wk3); }
  double factor() { local(); const int oa = s[a], ob = s[b]; s[a] = na; s[b] = nb_; patch(); an = contract(Gn.data()); s[a] = oa; s[b] = ob; patch(); return an / av; }
  void accept() {                                             // right after factor()
    const int nn_ = n; B0::accept(); gemm(1, 0, N, C, nn_, (R)-1, X_.data(), N, X.data(), C, (R)1, bTr.data(), C); gemm(0, 0, C, C, nn_, (R)-1, gu.data(), nn_, Y.data(), C, (R)1, Q.data(), C); Gl.swap(Gn); av = an; patch();
  }
  double logpsi() const { return B0::logpsi() + log(fabs(av)); }
  int sg0() const { return av < 0 ? -B0::sg : B0::sg; }
  long nf = 0;
  void sweep(double pswap, double pany) {
    for (int z = 0; z < L; z++) {
      double c = r.uni(); int i = r.below(L), j, x, y;
      if (c < pswap + pany) { j = c < pswap ? m->nn[4 * i + r.below(4)] : (i + 1 + r.below(L - 1)) % L; x = s[j]; y = s[i]; if (x == y) continue; }
      else { j = m->nn[4 * i + r.below(4)]; int bit = 1 + r.below(2); if (!((s[i] ^ s[j]) & bit)) continue; x = s[i] ^ bit; y = s[j] ^ bit; }
      this->prop++; double v = this->prepare(i, j, x, y); const double w = std::min(4.0, std::max(0.25, v * v));     // first test on psi0 alone, its ratio cut to 1/4 .. 4: next to a zero of psi0 the bracket makes up for any ratio, and an uncut first test traps the chain
      if (v == 0 || !(r.uni() < w)) continue; nf++; v *= factor(); if (r.uni() < v * v / w) { accept(); this->acc++; }
    }
  }
  template <class F> double connected(F&& f) {                // sum of H(x, x') psi0(x') / psi0(x) times f, x' != x
    double e = 0; for (int w = 0; w < (m->t2 != 0 ? 2 : 1); w++) { const double t = w ? m->t2 : 1.0; const int* nb = w ? m->nd : m->nn; for (int i = 0; i < L; i++) for (int d = 0; d < 4; d++) { int j = nb[4 * i + d]; for (int bit = 1; bit <= 2; bit++) if ((s[i] & bit) && !(s[j] & bit)) { double v = -t * this->prepare(i, j, s[i] ^ bit, s[j] ^ bit); if (v != 0) e += f(v); } } } return e; }
  double diagonal() const { double e = 0; for (int i = 0; i < L; i++) if (s[i] == 3) e += m->U; return e; }
  double eloc() { cache(); double e = diagonal() + connected([&](double v) { return v * factor(); }); cached = false; return e; }
};
// forward derivatives of the value of one bond with respect to its 16 matrix elements
struct Du { double v, d[16]; };
static inline Du operator+(Du a, const Du& b) { a.v += b.v; for (int i = 0; i < 16; i++) a.d[i] += b.d[i]; return a; }
static inline Du operator-(Du a, const Du& b) { a.v -= b.v; for (int i = 0; i < 16; i++) a.d[i] -= b.d[i]; return a; }
static inline Du operator*(const Du& a, const Du& b) { Du c; c.v = a.v * b.v; for (int i = 0; i < 16; i++) c.d[i] = a.v * b.d[i] + a.d[i] * b.v; return c; }
static inline Du operator*(double a, Du b) { b.v *= a; for (int i = 0; i < 16; i++) b.d[i] *= a; return b; }
template <class T> static T bond(const double* c, const T* g0, const T* h, const T* A, const T* B, double ei, double ej, bool same) {
  const double ee = ei * ej; T ni = g0[0] + g0[3], zi = g0[0] - g0[3], xi = ei * (g0[2] + g0[1]), yi = ei * (g0[2] - g0[1]), nj = h[0] + h[3], zj = h[0] - h[3], xj = ej * (h[2] + h[1]), yj = ej * (h[2] - h[1]);
  T z = c[0] * (ni * nj - (A[0] * B[0] + A[1] * B[2] + A[2] * B[1] + A[3] * B[3])) + c[1] * (zi * zj - (A[0] * B[0] - A[1] * B[2] - A[2] * B[1] + A[3] * B[3])) + c[2] * (xi * xj - ee * (A[3] * B[0] + A[2] * B[2] + A[1] * B[1] + A[0] * B[3])) + (-c[3]) * (yi * yj + ee * (A[3] * B[0] - A[2] * B[2] - A[1] * B[1] + A[0] * B[3])) + c[4] * (ni * xj - ej * (A[1] * B[0] + A[0] * B[2] + A[3] * B[1] + A[2] * B[3])) + c[5] * (ni * zj - (A[0] * B[0] - A[1] * B[2] + A[2] * B[1] - A[3] * B[3])) + c[6] * ni + c[7] * xi + c[8] * zi;
  if (!same) z = z + c[9] * B[0] + c[10] * (B[0] * g0[3] - g0[2] * B[1]) + c[11] * (B[0] * h[3] - B[2] * h[1]) + c[12] * B[3] + c[13] * (B[3] * g0[0] - g0[1] * B[2]) + c[14] * (B[3] * h[0] - B[1] * h[2]) + c[15] * (B[0] * B[3] - B[2] * B[1]); return z; }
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
// derivatives of log|psi| with respect to the numbers of psi0 (classes as in ceval) and class sums of the raw features weighted by d log a / d t_i (so F is d log|psi| / d c), osh: sum of these weights (derivative for a shift of every t_i). With Lam = d log a / dG and T = Phi M^-1, bT = b Phi M^-1:
//   dR enters through  W1 = T^T + bT^T Lam Q^T,   Phi <- (1 + X) Phi through  R^T (T^T - bT^T Lam (g - Q)^T) + b Lam (g - Q)^T
int rgrad(const Pars* p, const RPars* q, const double* bmat, const double* coef, double c0, int n, const int8_t* conf, double* ol, double* osh, int* osg, int nP, const int* cb, const int* cf0, const int* cfm, const int* chop, const int* ckap, const int* cja, const int* cO, const float* gO, const int* cJ, float* O, int K, const int* lab, float* F) {
  Model m; *(Pars*)&m = *p; m.prep(); tables(); scipy_openblas_set_num_threads64_(1); const int L = m.L, C = 2 * L, KB = m.KB, N = m.N; int bad = 0; const size_t P = (size_t)q->ncl * q->nsh * NTOT;
  #pragma omp parallel reduction(+ : bad)
  { RChain<double> c; c.init(&m, q, coef, c0); std::vector<double> H((size_t)C * C), g(nP + 1), f(P), fc(K + 1), Lam((size_t)C * C), LT((size_t)C * C), U((size_t)N * C), W1((size_t)N * C), W2((size_t)N * C), TR((size_t)C * C), TE((size_t)N * C), G1((size_t)C * C), G2((size_t)C * C), wt(L), TT((size_t)C * C); std::vector<std::pair<int, int>> nz;
    #pragma omp for schedule(dynamic, 1)
    for (int z = 0; z < n; z++) {
      memcpy(c.s.data(), conf + (size_t)z * L, L); float* Oz = O + (size_t)z * nP; if (!c.refresh()) { bad++; ol[z] = -INFINITY; osh[z] = 0; osg[z] = 0; memset(Oz, 0, sizeof(float) * nP); memset(F + (size_t)z * K, 0, sizeof(float) * K); continue; }
      c.bracket(wt.data()); osh[z] = 0; for (int i = 0; i < L; i++) osh[z] += wt[i]; ol[z] = c.logpsi(); osg[z] = c.sg0(); const int8_t* s = c.s.data(); std::fill(f.begin(), f.end(), 0.0); std::fill(fc.begin(), fc.end(), 0.0); c.features(c.Gl.data(), s, 1.0, f.data(), wt.data()); for (size_t k = 0; k < P; k++) fc[lab[k] + 1] += f[k]; for (int k = 0; k < K; k++) F[(size_t)z * K + k] = (float)fc[k + 1];
      std::fill(Lam.begin(), Lam.end(), 0.0); const int ns = q->ns;
      for (int i = 0; i < L; i++) for (int d = 0; d < ns; d++) {
        const int j = q->nbS[i * ns + d], bk = q->bk[d], st_[4] = {i, j, j, i}, sl[4] = {0, 0, bk, d}, cc[4] = {i, j, i, j}, aa[4] = {i, j, j, i}; Du v[16]; double cf[16];
        for (int e = 0; e < 16; e++) cf[e] = c.cft[(size_t)((q->ycl[i] * q->nsh + q->shS[d]) * 16 + s[i] * 4 + s[j]) * 16 + e];
        for (int b = 0; b < 4; b++) for (int e = 0; e < 4; e++) { Du& x = v[4 * b + e]; memset(x.d, 0, sizeof x.d); x.v = c.Gl[(size_t)(4 * sl[b] + e) * L + st_[b]]; x.d[4 * b + e] = 1; }
        Du r = bond<Du>(cf, v, v + 4, v + 8, v + 12, q->eta[i], q->eta[j], d == 0); for (int b = 0; b < 4; b++) for (int e = 0; e < 4; e++) Lam[(size_t)((e >> 1) * L + cc[b]) * C + (e & 1) * L + aa[b]] += wt[i] * r.d[4 * b + e];
      }
      std::fill(U.begin(), U.end(), 0.0); nz.clear(); for (int y = 0; y < C; y++) for (int x = 0; x < C; x++) if (Lam[(size_t)y * C + x] != 0) nz.push_back({y, x});     // Lam holds about 20 entries a row
      for (int k = 0; k < N; k++) { const double* u = &c.bTr[(size_t)k * C]; double* o = &U[(size_t)k * C]; for (auto& e : nz) o[e.second] += u[e.first] * Lam[(size_t)e.first * C + e.second]; } c.cache(); for (size_t k = 0; k < TR.size(); k++) TR[k] = q->g[k] - c.Q[k];
      for (int k = 0; k < N * C; k++) W1[k] = W2[k] = c.Tr[k]; gemm(0, 1, N, C, C, 1.0, U.data(), C, c.Q.data(), C, 1.0, W1.data(), C); gemm(0, 1, N, C, C, -1.0, U.data(), C, TR.data(), C, 1.0, W2.data(), C);
      std::fill(g.begin(), g.end(), 0.0); std::fill(G1.begin(), G1.end(), 0.0); std::fill(G2.begin(), G2.end(), 0.0); double* o = g.data() + 1;
      for (int k = 0; k < N; k++) for (int y = 0; y < C; y++) { double v = 0; for (int e = 0; e < ES; e++) v += c.E[(size_t)y * ES + e] * W1[(size_t)k * C + m.tg[y * ES + e]]; TE[(size_t)k * C + y] = v; }
      for (int k = 0; k < N; k++) { int r = c.at[k], t = r / L, i = r - t * L, pr = s[i] == 3; const double* e = &TE[(size_t)k * C]; for (int d = 0; d < KB; d++) { int j = m.nbB[i * KB + d]; double x = e[t * L + j]; o[cb[d]] += x; if (d < 5) o[ckap[(d * 2 + pr) * 4 + c.st(s[j], t)]] += x; const double w = c.bel(d, pr, c.st(s[j], t)); if (w != 0) { c.axpy(C, w, &W1[(size_t)k * C], &G1[(size_t)(t * L + j) * C]); c.axpy(C, w, &W2[(size_t)k * C], &G2[(size_t)(t * L + j) * C]); } } }
      for (int y = 0; y < C; y++) for (int x = 0; x < C; x++) TT[(size_t)x * C + y] = TR[(size_t)y * C + x]; std::fill(LT.begin(), LT.end(), 0.0); for (auto& e : nz) c.axpy(C, Lam[(size_t)e.first * C + e.second], &TT[(size_t)e.second * C], &LT[(size_t)e.first * C]);
      for (int t = 0; t < 2; t++) gemm(0, 0, L, C, L, 1.0, bmat + (size_t)t * L * (C + 1), C, LT.data() + (size_t)t * L * C, C, 0.0, H.data() + (size_t)t * L * C, C);     // b is diagonal in spin
      for (int y = 0; y < C; y++) {
        const double *u = &G1[(size_t)y * C], *w = &G2[(size_t)y * C], *E = &c.E[(size_t)y * ES]; const int* t = &m.tg[y * ES]; int cd = c.code[y / L][y % L], x = cd & 3; double D = E[0], v = 0; for (int e = 0; e < ES; e++) v += E[e] * u[t[e]];
        o[cf0[cd]] += v; o[cfm[cd]] += D * m.prof[y % L] * u[t[1]]; for (int d = 0; d < 4; d++) o[chop[(d * 4 + x) * 4 + (cd / PW[d + 1] & 3)]] += D * u[t[2 + d]]; for (int e = 0; e < ES; e++) if (E[e] != 0) c.axpy(C, E[e], w, &H[(size_t)t[e] * C]);
      }
      for (size_t k = 0; k < H.size(); k++) o[cO[k]] += gO[k] * H[k];
      for (int i = 0; i < L; i++) { o[cja[c.code[0][i]]] += 1; double x[3] = {(double)::Q(s[i]), (double)Sz(s[i]), (double)Pd(s[i])}; for (int f_ = 0; f_ < 3; f_++) if (x[f_] != 0) { const int* cj = cJ + ((size_t)f_ * L + i) * L; for (int b = 0; b < L; b++) o[cj[b]] += 0.5 * x[f_] * (f_ == 0 ? ::Q(s[b]) : f_ == 1 ? Sz(s[b]) : Pd(s[b])); } }
      for (int k = 0; k < nP; k++) Oz[k] = (float)o[k];
    } }
  return bad; }
}
