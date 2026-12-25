// Conditioned circuits with pairing: psi(x) = J(x) Pf[ R F R^T ],  R = P_x B(x) E(x) as in cbf.cpp,  F (2L, 2L) antisymmetric pair function over the spin orbitals.
// Kept: the antisymmetric matrix Omega = [[Q, -T^T], [T, G]] over electrons and spin orbitals, Q = (R F R^T)^-1, T = F R^T Q, G = F + T (F R^T)^T.
// A move is R' = R + U V with n columns; with b = U + V^T side by side, K = J + b^T Omega b (2n, 2n): psi'/psi = Pf K / Pf J and Omega' = Omega + (Omega b) K^-1 (Omega b)^T.
#include "cbf.cpp"
extern "C" void scipy_zheevd_64_(const char*, const char*, const I*, double*, const I*, double*, double*, const I*, double*, const I*, I*, const I*, I*, size_t, size_t);
static const int BL = 48;
static double pfaff(double* a, int n, double* lg, int* sg) {      // destroys a; returns Pf unless lg is given
  double p = 1; if (lg) { *lg = 0; *sg = 1; }
  for (int k = 0; k + 1 < n; k += 2) {
    int q = k + 1; for (int i = k + 2; i < n; i++) if (fabs(a[k * n + i]) > fabs(a[k * n + q])) q = i;
    double v = a[k * n + q]; if (v == 0) { if (lg) *sg = 0; return 0; }
    if (q != k + 1) { for (int i = k; i < n; i++) std::swap(a[(k + 1) * n + i], a[q * n + i]); for (int i = k; i < n; i++) std::swap(a[i * n + k + 1], a[i * n + q]); if (lg) *sg = -*sg; else p = -p; }
    if (lg) { *lg += log(fabs(v)); if (v < 0) *sg = -*sg; } else p *= v;
    const double* x = a + (size_t)k * n, *y = a + (size_t)(k + 1) * n; double iv = 1 / v;          // Schur complement: a_ij += (y_i x_j - x_i y_j) / v
    for (int i = k + 2; i < n; i++) { double f = y[i] * iv, g = x[i] * iv; double* o = a + (size_t)i * n;
      #pragma omp simd
      for (int j = k + 2; j < n; j++) o[j] += f * x[j] - g * y[j]; }
  } return p; }
template <class R> struct PChain {
  double rr = 0;
  const Model* m; const double* F; int L, N, C, KB, D; std::vector<int8_t> s; std::vector<int> at, idx, slot, code[2]; std::vector<double> E, fq, fs, fp, Rm, A2, work; std::vector<R> Om, ob, ot, EY, BU; bool ca = false; std::vector<std::vector<std::pair<int, int>>> r5; std::vector<I> piv; double lj, lpf; int sg; Rng r; long acc = 0, prop = 0;
  int a, b, na, nb_, n; double dj, ratio; int nA, A[24], ncode[24]; double nE[24][ES], dE[24][ES]; std::vector<std::vector<std::pair<int, double>>> bl; double K[4 * RM * RM]; int nR, Rk[4], Rn[4]; bool mv[4];
  std::vector<double> Fd;
  std::vector<double> W, lam;                              // F = W D W^T: columns 2j, 2j+1 of W span pair j with D(2j, 2j+1) = -lam[j]
  void split() {
    std::vector<double> z(2 * (size_t)C * C); for (int c = 0; c < C; c++) for (int e = 0; e < C; e++) z[2 * ((size_t)e * C + c) + 1] = F[(size_t)c * C + e];      // i F, column by column
    I n_ = C, info, lw = -1, lr = -1, li = -1, iq; double wq[2], rq; std::vector<double> e(C); scipy_zheevd_64_("V", "L", &n_, z.data(), &n_, e.data(), wq, &lw, &rq, &lr, &iq, &li, &info, 1, 1); lw = (I)wq[0]; lr = (I)rq; li = iq; std::vector<double> w1(2 * lw), w2(lr); std::vector<I> w3(li);
    scipy_zheevd_64_("V", "L", &n_, z.data(), &n_, e.data(), w1.data(), &lw, w2.data(), &lr, w3.data(), &li, &info, 1, 1); W.assign((size_t)C * C, 0); lam.assign(L, 0);
    for (int j = 0; j < L; j++) { const double* v = &z[2 * (size_t)(C - 1 - j) * C]; lam[j] = e[C - 1 - j]; for (int c = 0; c < C; c++) { W[(size_t)c * C + 2 * j] = M_SQRT2 * v[2 * c]; W[(size_t)c * C + 2 * j + 1] = M_SQRT2 * v[2 * c + 1]; } } }
  void init(const Model* m_, const double* F_) { m = m_; F = F_; L = m->L; N = m->N; C = 2 * L; KB = m->KB; D = N + C; s.assign(L, 0); at.assign(N, 0); idx.assign(C, -1); slot.assign((size_t)L * L, -1); for (int i = 0; i < L; i++) for (int d = 0; d < KB; d++) slot[(size_t)i * L + m->nbB[i * KB + d]] = d;
    split(); code[0].assign(L, 0); code[1] = code[0]; E.assign((size_t)C * ES, 0); fq.assign(L, 0); fs = fq; fp = fq; Om.assign((size_t)D * D, 0); Rm.assign((size_t)N * C, 0); A2.assign((size_t)N * N, 0); piv.resize(N); bl.resize(2 * RM); ob.assign((size_t)2 * RM * D, 0); ot = ob; EY.assign((size_t)C * D, 0); BU = EY; r5.resize(L); for (int j = 0; j < L; j++) for (auto& e : m->rB[j]) if (e.second < 5) r5[j].push_back(e); }
  static int st(int x, int t) { return t ? SW[x] : x; }
  int star(int i, int t) const { int v = st(s[i], t); for (int d = 0; d < 4; d++) v += PW[d + 1] * st(s[m->nn[4 * i + d]], t); return v; }
  void erow(int c, int cd, double* e) const { double Dd = m->ef[cd]; e[0] = Dd; e[1] = Dd * m->prof[c % L] * m->fm[cd]; int x = cd & 3; for (int d = 0; d < 4; d++) e[2 + d] = Dd * m->hop[(d * 4 + x) * 4 + (cd / PW[d + 1] & 3)]; }
  double bel(int sl, int paired, int xj) const { return m->b[sl] + (sl < 5 ? m->kap[(sl * 2 + paired) * 4 + xj] : 0.0); }
  bool refresh() {
    int k = 0; std::fill(idx.begin(), idx.end(), -1); for (int c = 0; c < C; c++) if (s[c % L] >> (c / L) & 1) { if (k >= N) return false; at[k] = c; idx[c] = k++; } if (k != N) return false;
    lj = 0; for (int t = 0; t < 2; t++) for (int i = 0; i < L; i++) { code[t][i] = star(i, t); erow(t * L + i, code[t][i], &E[(size_t)(t * L + i) * ES]); if (!t) lj += m->ja[code[0][i]]; }
    std::fill(Rm.begin(), Rm.end(), 0.0); for (int q = 0; q < N; q++) { int c = at[q], t = c / L, i = c - t * L, pr = s[i] == 3; for (int d = 0; d < KB; d++) { int j = m->nbB[i * KB + d]; double x = bel(d, pr, st(s[j], t)); int o = t * L + j; for (int e = 0; e < ES; e++) Rm[(size_t)q * C + m->tg[o * ES + e]] += x * E[(size_t)o * ES + e]; } }
    // F = W D W^T with D = pairs of size lam, largest first; R W = Ro [1, X] and A = R F R^T = Ro (Do + X De X^T) Ro^T = Ro M Ro^T. Written this way the large amplitudes cancel by hand:
    //   F - F R^T A^-1 R F has the blocks Do M^-1 X De X^T, -Do M^-1 X De and De - De X^T M^-1 X De, none of which is a difference of large numbers.
    const int ne = C - N; const size_t N_ = N; auto lu = [&](std::vector<double>& a, double* ld, int* sd) { I n_ = N, info; if (work.size() < 64 * N_) work.resize(64 * N_); I lw = work.size(); scipy_dgetrf_64_(&n_, &n_, a.data(), &n_, piv.data(), &info); if (info) return false;
      if (ld) { *ld = 0; *sd = 1; for (int i = 0; i < N; i++) { double d = a[(size_t)i * N + i]; *ld += log(fabs(d)); if ((d < 0) != (piv[i] != i + 1)) *sd = -*sd; } } scipy_dgetri_64_(&n_, a.data(), &n_, piv.data(), work.data(), &lw, &info); return info == 0; };
    std::vector<double> RW(N_ * C), Ri(N_ * N), Re(N_ * ne), X(N_ * ne), XD(N_ * ne), Y(N_ * N), M(N_ * N), P(N_ * N), Q(N_ * N), T1((size_t)C * N), TT((size_t)C * N), G1((size_t)C * C), G2((size_t)C * C), MY(N_ * N), MX(N_ * ne);
    gemm(0, 0, N, C, C, 1.0, Rm.data(), C, W.data(), C, 0.0, RW.data(), C); for (int i = 0; i < N; i++) { memcpy(&Ri[i * N_], &RW[(size_t)i * C], 8 * N_); memcpy(&Re[(size_t)i * ne], &RW[(size_t)i * C + N], 8 * (size_t)ne); }
    double ld; int sd; if (!lu(Ri, &ld, &sd)) return false; gemm(0, 0, N, ne, N, 1.0, Ri.data(), N, Re.data(), ne, 0.0, X.data(), ne);
    auto DR = [&](const double* a, double* o, int w, const double* l, int rows) { for (int j = 0; j < rows; j += 2) for (int q = 0; q < w; q++) { o[(size_t)j * w + q] = -l[j / 2] * a[(size_t)(j + 1) * w + q]; o[(size_t)(j + 1) * w + q] = l[j / 2] * a[(size_t)j * w + q]; } };      // D a
    const double *lo = lam.data(), *le = lo + N / 2; for (int i = 0; i < N; i++) for (int j = 0; j < ne; j += 2) { XD[(size_t)i * ne + j] = le[j / 2] * X[(size_t)i * ne + j + 1]; XD[(size_t)i * ne + j + 1] = -le[j / 2] * X[(size_t)i * ne + j]; }
    gemm(0, 1, N, N, ne, 1.0, XD.data(), ne, X.data(), ne, 0.0, Y.data(), N); auto anti = [&](std::vector<double>& a, size_t n) { for (size_t i = 0; i < n; i++) { a[i * n + i] = 0; for (size_t j = 0; j < i; j++) { double v = .5 * (a[i * n + j] - a[j * n + i]); a[i * n + j] = v; a[j * n + i] = -v; } } }; anti(Y, N);
    std::vector<double> sc(N); double ls = 0; for (int i = 0; i < N; i++) { sc[i] = 1 / sqrt(lo[i / 2]); ls -= log(sc[i]); } M = Y; for (int j = 0; j < N; j += 2) { M[(size_t)j * N + j + 1] -= lo[j / 2]; M[(size_t)(j + 1) * N + j] += lo[j / 2]; }
    for (int i = 0; i < N; i++) for (int j = 0; j < N; j++) M[(size_t)i * N + j] *= sc[i] * sc[j]; A2 = M; pfaff(A2.data(), N, &lpf, &sg); if (!sg) return false; lpf += ls + ld; sg *= sd;
    if (!lu(M, nullptr, nullptr)) return false; for (int i = 0; i < N; i++) for (int j = 0; j < N; j++) M[(size_t)i * N + j] *= sc[i] * sc[j]; anti(M, N);      // now M^-1
    gemm(0, 0, N, N, N, 1.0, M.data(), N, Ri.data(), N, 0.0, P.data(), N); gemm(1, 0, N, N, N, 1.0, Ri.data(), N, P.data(), N, 0.0, Q.data(), N);
    DR(P.data(), T1.data(), N, lo, N); gemm(1, 0, ne, N, N, -1.0, XD.data(), ne, P.data(), N, 0.0, &T1[N_ * N], N); gemm(0, 0, C, N, C, 1.0, W.data(), C, T1.data(), N, 0.0, TT.data(), N);
    gemm(0, 0, N, N, N, 1.0, M.data(), N, Y.data(), N, 0.0, MY.data(), N); gemm(0, 0, N, ne, N, -1.0, M.data(), N, XD.data(), ne, 0.0, MX.data(), ne); std::vector<double> oo(N_ * N), oe(N_ * ne), ee((size_t)ne * ne); DR(MY.data(), oo.data(), N, lo, N); DR(MX.data(), oe.data(), ne, lo, N);
    gemm(1, 0, ne, ne, N, -1.0, XD.data(), ne, MX.data(), ne, 0.0, ee.data(), ne); for (int j = 0; j < ne; j += 2) { ee[(size_t)j * ne + j + 1] -= le[j / 2]; ee[(size_t)(j + 1) * ne + j] += le[j / 2]; }
    for (int i = 0; i < N; i++) { memcpy(&G1[(size_t)i * C], &oo[i * N_], 8 * N_); for (int j = 0; j < ne; j++) { G1[(size_t)i * C + N + j] = oe[(size_t)i * ne + j]; G1[(size_t)(N + j) * C + i] = -oe[(size_t)i * ne + j]; } } for (int i = 0; i < ne; i++) memcpy(&G1[(size_t)(N + i) * C + N], &ee[(size_t)i * ne], 8 * (size_t)ne);
    gemm(0, 0, C, C, C, 1.0, W.data(), C, G1.data(), C, 0.0, G2.data(), C); gemm(0, 1, C, C, C, 1.0, G2.data(), C, W.data(), C, 0.0, G1.data(), C);
    for (int i = 0; i < N; i++) { for (int j = 0; j < N; j++) Om[(size_t)i * D + j] = (R)(.5 * (Q[(size_t)i * N + j] - Q[(size_t)j * N + i])); for (int c = 0; c < C; c++) { double v = TT[(size_t)c * N + i]; Om[(size_t)(N + c) * D + i] = (R)v; Om[(size_t)i * D + N + c] = (R)-v; } }
    for (int c = 0; c < C; c++) for (int e = 0; e < C; e++) Om[(size_t)(N + c) * D + N + e] = (R)(.5 * (G1[(size_t)c * C + e] - G1[(size_t)e * C + c]));
    for (int i = 0; i < L; i++) { double x = 0, y = 0, p = 0; const double *w = m->w + (size_t)i * L, *u = m->u + (size_t)i * L, *v = m->v + (size_t)i * L; for (int j = 0; j < L; j++) { x += w[j] * ::Q(s[j]); y += u[j] * Sz(s[j]); p += v[j] * Pd(s[j]); } fq[i] = x; fs[i] = y; fp[i] = p; lj += 0.5 * (x * ::Q(s[i]) + y * Sz(s[i]) + p * Pd(s[i])); }
    return true; }
  double prepare(int a_, int b_, int na_, int nb2) {
    a = a_; b = b_; na = na_; nb_ = nb2; const int oa = s[a], ob_ = s[b];
    auto quad = [&](const double* w, const double* f, int xa, int xb) { return xa * f[a] + xb * f[b] + 0.5 * (xa * xa * w[(size_t)a * L + a] + xb * xb * w[(size_t)b * L + b]) + xa * xb * w[(size_t)a * L + b]; };
    dj = quad(m->w, fq.data(), ::Q(na) - ::Q(oa), ::Q(nb2) - ::Q(ob_)) + quad(m->u, fs.data(), Sz(na) - Sz(oa), Sz(nb2) - Sz(ob_)) + quad(m->v, fp.data(), Pd(na) - Pd(oa), Pd(nb2) - Pd(ob_));
    int sites[10], ns = 0; auto add = [&](int i) { for (int q = 0; q < ns; q++) if (sites[q] == i) return; sites[ns++] = i; }; add(a); add(b); for (int d = 0; d < 4; d++) { add(m->nn[4 * a + d]); add(m->nn[4 * b + d]); }
    auto s2 = [&](int i) { return i == a ? na_ : i == b ? nb2 : (int)s[i]; };
    auto old = [&](int i) { return i == a ? oa : i == b ? ob_ : (int)s[i]; }; s[a] = na; s[b] = nb2; nA = 0;
    for (int q = 0; q < ns; q++) for (int t = 0; t < 2; t++) { int i = sites[q], c = t * L + i, cd = star(i, t); if (!t) dj += m->ja[cd] - m->ja[code[0][i]]; const double* o = &E[(size_t)c * ES]; bool ch = false; erow(c, cd, nE[nA]); for (int e = 0; e < ES; e++) { dE[nA][e] = nE[nA][e] - o[e]; if (fabs(dE[nA][e]) > 1e-14) ch = true; } if (ch) { A[nA] = c; ncode[nA++] = cd; } }
    nR = 0; for (int t = 0; t < 2; t++) { bool a0 = oa >> t & 1, a1 = na >> t & 1, b0 = ob_ >> t & 1, b1 = nb2 >> t & 1; if (a0 != a1) { Rk[nR] = idx[t * L + (a0 ? a : b)]; Rn[nR] = t * L + (a0 ? b : a); mv[nR++] = true; } else if (m->hask) { if (a0 && a1) { Rk[nR] = idx[t * L + a]; Rn[nR] = t * L + a; mv[nR++] = false; } if (b0 && b1) { Rk[nR] = idx[t * L + b]; Rn[nR] = t * L + b; mv[nR++] = false; } } }
    auto isR = [&](int k) { for (int q = 0; q < nR; q++) if (Rk[q] == k) return true; return false; };

    const int nC = m->hask ? 4 : 0; n = nA + nC + nR; for (int z = 0; z < 2 * n; z++) bl[z].clear();       // b: columns 0..n-1 hold U (index = electron), n..2n-1 hold V (index = N + spin orbital)
    for (int y = 0; y < nA; y++) { int c = A[y], t = c / L, j = c - t * L, xj = st(s[j], t); for (auto& e : m->rB[j]) { int i = e.first, k = idx[t * L + i]; if (k < 0 || isR(k)) continue; double x = bel(e.second, s[i] == 3, xj); if (x != 0) bl[y].push_back({k, x}); }
      for (int q = 0; q < nR; q++) if (Rn[q] / L == t) { int i = Rn[q] % L, d = slot[(size_t)i * L + j]; if (d >= 0) bl[y].push_back({Rk[q], bel(d, s[i] == 3, xj)}); }
      for (int e = 0; e < ES; e++) if (dE[y][e] != 0) bl[n + y].push_back({N + m->tg[c * ES + e], dE[y][e]}); }
    for (int y = 0; y < nC; y++) { int c = y / 2 * L + (y % 2 ? b : a), t = c / L, j = c - t * L, z = nA + y, o = st(old(j), t), w = st(s[j], t); for (int d = 0; d < 4; d++) { int i = m->nn[4 * j + d], k = idx[t * L + i]; if (i == a || i == b || k < 0) continue; int sl = 1; while (m->nbB[i * KB + sl] != j) sl++; int pr = s[i] == 3; double x = m->kap[(sl * 2 + pr) * 4 + w] - m->kap[(sl * 2 + pr) * 4 + o]; if (x != 0) bl[z].push_back({k, x}); }
      for (int e = 0; e < ES; e++) bl[n + z].push_back({N + m->tg[c * ES + e], E[(size_t)c * ES + e]}); }
    for (int q = 0; q < nR; q++) { int z = nA + nC + q, t = Rn[q] / L, i = Rn[q] - t * L, pr = s[i] == 3, po = old(i) == 3, nd = mv[q] ? KB : 5; bl[z].push_back({Rk[q], 1.0}); for (int d = 0; d < nd; d++) { int j = m->nbB[i * KB + d], c = t * L + j; double x = bel(d, pr, st(s[j], t)); if (!mv[q]) x -= bel(d, po, st(old(j), t)); if (x != 0 && !(ca && nR < 2)) for (int e = 0; e < ES; e++) bl[n + z].push_back({N + m->tg[c * ES + e], x * E[(size_t)c * ES + e]}); } }        // a single row meets only itself, which gives zero
    s[a] = oa; s[b] = ob_;
    if (!ca) {
    for (int z = 0; z < 2 * n; z++) { R* o = &ob[(size_t)z * D]; memset(o, 0, sizeof(R) * D); for (auto& e : bl[z]) { const R f = (R)-e.second, *w = &Om[(size_t)e.first * D];       // (Omega b)^T = -b^T Omega
        #pragma omp simd
        for (int q = 0; q < D; q++) o[q] += f * w[q]; } }
    } else {                                              // inside eloc Omega is fixed: start from the products kept by cache()
      auto axpy = [&](R* o, double f_, const R* w) { const R f = (R)f_;
        #pragma omp simd
        for (int q = 0; q < D; q++) o[q] += f * w[q]; };
      auto direct = [&](int z) { R* o = &ob[(size_t)z * D]; memset(o, 0, sizeof(R) * D); for (auto& e : bl[z]) axpy(o, -e.second, &Om[(size_t)e.first * D]); };
      for (int y = 0; y < nA; y++) { const int c = A[y], t = c / L, j = c - t * L, xj = st(s2(j), t); R* o = &ob[(size_t)y * D]; memcpy(o, &BU[(size_t)c * D], sizeof(R) * D);
        for (auto& e : r5[j]) { int k = idx[t * L + e.first]; if (k < 0 || isR(k)) continue; double x = m->kap[(e.second * 2 + (s2(e.first) == 3)) * 4 + xj]; if (x != 0) axpy(o, -x, &Om[(size_t)k * D]); }
        for (int q = 0; q < nR; q++) if (Rn[q] / L == t) { int d = slot[(size_t)(at[Rk[q]] % L) * L + j], i = Rn[q] % L, d2 = slot[(size_t)i * L + j]; double x = (d >= 0 ? m->b[d] : 0.0) - (d2 >= 0 ? bel(d2, s2(i) == 3, xj) : 0.0); if (x != 0) axpy(o, x, &Om[(size_t)Rk[q] * D]); }
        direct(n + y); }
      for (int y = 0; y < nC; y++) { direct(nA + y); memcpy(&ob[(size_t)(n + nA + y) * D], &EY[(size_t)(y / 2 * L + (y % 2 ? b : a)) * D], sizeof(R) * D); }
      for (int q = 0; q < nR; q++) { direct(nA + nC + q); if (!mv[q]) { direct(n + nA + nC + q); continue; } R* o = &ob[(size_t)(n + nA + nC + q) * D]; memset(o, 0, sizeof(R) * D); int t = Rn[q] / L, i = Rn[q] - t * L, pr = s2(i) == 3; for (int d = 0; d < KB; d++) { int j = m->nbB[i * KB + d]; double x = bel(d, pr, st(s2(j), t)); if (x != 0) axpy(o, x, &EY[(size_t)(t * L + j) * D]); } }
    }
    for (int q = 0; q < nR; q++) if (mv[q]) ob[(size_t)(n + nA + nC + q) * D + Rk[q]] += 1;                     // minus the old row: Omega (-R_k) = +1 on electron k, 0 elsewhere
    const int w = 2 * n; for (int q0 = 0; q0 < D; q0 += 16) for (int z = 0; z < w; z++) { const R* x = &ob[(size_t)z * D]; for (int q = q0; q < std::min(D, q0 + 16); q++) ot[(size_t)q * w + z] = x[q]; }
    const int far = n + nA + nC;                          // from here on: rows of moved electrons, whose lists are long
    auto rowk = [&](int y, int z0, int z1) { double* k = K + y * w; for (int z = z0; z < z1; z++) k[z] = 0; for (auto& e : bl[y]) { const R* x = &ot[(size_t)e.first * w]; const double f = e.second;
        #pragma omp simd
        for (int z = z0; z < z1; z++) k[z] += f * x[z]; } };
    if (!ca) for (int y = 0; y < w; y++) rowk(y, 0, w);
    else { for (int y = 0; y < n; y++) { rowk(y, 0, n); rowk(y, far, w); } for (int y = n; y < far; y++) rowk(y, 0, w); for (int y = far; y < w; y++) rowk(y, far, w);        // the other blocks by antisymmetry
      for (int y = 0; y < n; y++) for (int z = n; z < far; z++) K[y * w + z] = -K[z * w + y]; for (int y = far; y < w; y++) for (int z = 0; z < far; z++) K[y * w + z] = -K[z * w + y]; }
    // the old rows also have to be taken off on the left: -R_k Omega b = b restricted to electron k, i.e. minus U(k, z)
    if (!ca) for (int q = 0; q < nR; q++) if (mv[q]) { int y = n + nA + nC + q; for (int z = 0; z < n; z++) for (auto& e : bl[z]) if (e.first == Rk[q]) K[y * w + z] -= e.second; }
    for (int z = 0; z < n; z++) { K[z * w + n + z] -= 1; K[(n + z) * w + z] += 1; }
    for (int y = 0; y < w; y++) for (int z = 0; z < y; z++) { double v = .5 * (K[y * w + z] - K[z * w + y]); K[y * w + z] = v; K[z * w + y] = -v; } for (int y = 0; y < w; y++) K[y * w + y] = 0;
    double Kc[4 * RM * RM]; memcpy(Kc, K, sizeof(double) * w * w); ratio = pfaff(Kc, w, nullptr, nullptr) * ((n * (n + 1) / 2) % 2 ? -1 : 1); return ratio * exp(dj); }
  void accept() {
    const int w = 2 * n; std::vector<double> Ki(K, K + (size_t)w * w); std::vector<R> X((size_t)w * D), Kr((size_t)w * w); std::vector<I> pv(w); I nn_ = w, info, lw = 64 * w; std::vector<double> wk(lw); scipy_dgetrf_64_(&nn_, &nn_, Ki.data(), &nn_, pv.data(), &info); scipy_dgetri_64_(&nn_, Ki.data(), &nn_, pv.data(), wk.data(), &lw, &info);
    for (int q = 0; q < w * w; q++) Kr[q] = (R)Ki[q]; gemm(0, 0, w, D, w, (R)1, Kr.data(), w, ob.data(), D, (R)0, X.data(), D);
    for (int x0 = 0; x0 < D; x0 += BL) { const int nx = std::min(BL, D - x0); gemm(1, 0, nx, D - x0, w, (R)1, ob.data() + x0, D, X.data() + x0, D, (R)1, &Om[(size_t)x0 * D + x0], D);        // upper blocks only; the rest is minus the transpose
      for (int i = x0; i < x0 + nx; i++) { Om[(size_t)i * D + i] = 0; for (int j = i + 1; j < D; j++) Om[(size_t)j * D + i] = -Om[(size_t)i * D + j]; } }
    for (int q = 0; q < nA; q++) memcpy(&E[(size_t)A[q] * ES], nE[q], sizeof(nE[q])); lpf += log(fabs(ratio)); if (ratio < 0) sg = -sg;
    for (int q = 0; q < nR; q++) if (mv[q]) idx[at[Rk[q]]] = -1; for (int q = 0; q < nR; q++) if (mv[q]) { idx[Rn[q]] = Rk[q]; at[Rk[q]] = Rn[q]; }
    auto upd = [&](const double* w, double* f, int xa, int xb) { if (xa) for (int j = 0; j < L; j++) f[j] += xa * w[(size_t)a * L + j]; if (xb) for (int j = 0; j < L; j++) f[j] += xb * w[(size_t)b * L + j]; };
    upd(m->w, fq.data(), ::Q(na) - ::Q(s[a]), ::Q(nb_) - ::Q(s[b])); upd(m->u, fs.data(), Sz(na) - Sz(s[a]), Sz(nb_) - Sz(s[b])); upd(m->v, fp.data(), Pd(na) - Pd(s[a]), Pd(nb_) - Pd(s[b])); lj += dj; s[a] = na; s[b] = nb_;
    for (int e = 0; e < 2; e++) { int i = e ? b : a; for (int t = 0; t < 2; t++) { code[t][i] = star(i, t); for (int d = 0; d < 4; d++) { int j = m->nn[4 * i + d]; code[t][j] = star(j, t); } } } }
  void sweep(double pswap, double pany) { for (int q = 0; q < L; q++) { double c = r.uni(); int i = r.below(L), j, x, y; if (c < pswap + pany) { j = c < pswap ? m->nn[4 * i + r.below(4)] : (i + 1 + r.below(L - 1)) % L; x = s[j]; y = s[i]; if (x == y) continue; } else { j = m->nn[4 * i + r.below(4)]; int bit = 1 + r.below(2); if (!((s[i] ^ s[j]) & bit)) continue; x = s[i] ^ bit; y = s[j] ^ bit; } prop++; double v = prepare(i, j, x, y); if (r.uni() < v * v) { accept(); acc++; } } }
  void cache() {      // minus Omega times every row of E and times every column of the outer hopping without its conditioned part
    std::fill(EY.begin(), EY.end(), (R)0); std::fill(BU.begin(), BU.end(), (R)0); auto axpy = [&](R* o, double f_, const R* w) { const R f = (R)f_;
      #pragma omp simd
      for (int q = 0; q < D; q++) o[q] += f * w[q]; };
    for (int c = 0; c < C; c++) { for (int e = 0; e < ES; e++) { double x = E[(size_t)c * ES + e]; if (x != 0) axpy(&EY[(size_t)c * D], -x, &Om[(size_t)(N + m->tg[c * ES + e]) * D]); }
      int t = c / L; for (auto& e : m->rB[c - t * L]) { int k = idx[t * L + e.first]; if (k >= 0) axpy(&BU[(size_t)c * D], -m->b[e.second], &Om[(size_t)k * D]); } } }
  double eloc() { cache(); ca = true; rr = 0; double e = 0; for (int i = 0; i < L; i++) if (s[i] == 3) e += m->U; for (int i = 0; i < L; i++) for (int d = 0; d < 4; d++) { int j = m->nn[4 * i + d]; for (int bit = 1; bit <= 2; bit++) if ((s[i] & bit) && !(s[j] & bit)) { double v = prepare(i, j, s[i] ^ bit, s[j] ^ bit); e -= v; rr += v * v; } }
    if (m->t2 != 0) for (int i = 0; i < L; i++) for (int d = 0; d < 4; d++) { int j = m->dg[4 * i + d]; for (int bit = 1; bit <= 2; bit++) if ((s[i] & bit) && !(s[j] & bit)) { double v = m->t2 * prepare(i, j, s[i] ^ bit, s[j] ^ bit); e -= v; rr += v * v; } }
    ca = false; return e; }
  double logpsi() const { return lpf + lj; }
};
template <class R> int prun_(const Pars* p, const double* F, int nc, int8_t* conf, uint64_t* rng, int burn, int ns, int thin, double pswap, double pany, int every, int8_t* oc, double* oe, double* ol, double* info) {
  Model m; *(Pars*)&m = *p; m.prep(); scipy_openblas_set_num_threads64_(1); int L = m.L, bad = 0; double worst = 0; long A = 0, Pr = 0;
  #pragma omp parallel reduction(+ : bad, A, Pr) reduction(max : worst)
  { PChain<R> c; c.init(&m, F);
    #pragma omp for schedule(dynamic, 1)
    for (int z = 0; z < nc; z++) { memcpy(c.s.data(), conf + (size_t)z * L, L); memcpy(c.r.s, rng + 4 * z, 32); c.acc = c.prop = 0; if (!c.refresh()) { bad++; continue; } int t = 0;
      auto step = [&]() { c.sweep(pswap, pany); if (++t % every == 0) { double o = c.logpsi(); if (!c.refresh()) { bad++; return; } worst = std::max(worst, fabs(o - c.logpsi())); } };
      for (int q = 0; q < burn; q++) step(); for (int q = 0; q < ns; q++) { for (int y = 0; y < thin; y++) step(); size_t o = (size_t)q * nc + z; if (oc) memcpy(oc + o * L, c.s.data(), L); if (oe) oe[o] = c.eloc(); if (ol) ol[o] = c.logpsi(); }
      memcpy(conf + (size_t)z * L, c.s.data(), L); memcpy(rng + 4 * z, c.r.s, 32); A += c.acc; Pr += c.prop; } }
  info[0] = Pr ? (double)A / Pr : 0; info[1] = worst; info[2] = bad; return bad; }
extern "C" {
int prun2(int single, const Pars* p, const double* F, int nc, int8_t* conf, uint64_t* rng, int burn, int ns, int thin, double pswap, double pany, int every, int8_t* oc, double* oe, double* ol, double* info) {
  return single ? prun_<float>(p, F, nc, conf, rng, burn, ns, thin, pswap, pany, every, oc, oe, ol, info) : prun_<double>(p, F, nc, conf, rng, burn, ns, thin, pswap, pany, every, oc, oe, ol, info); }
// energies, log |psi|, sign; dF (nF, 2L, 2L) optional pair directions: O[n][nF] = d log psi / d (coefficient of dF)
int peval2(const Pars* p, const double* F, int n, const int8_t* conf, double* oe, double* ol, int* osg, int nF, const double* dF, double* O) {
  Model m; *(Pars*)&m = *p; m.prep(); scipy_openblas_set_num_threads64_(1); int L = m.L, bad = 0, C = 2 * L;
  #pragma omp parallel reduction(+ : bad)
  { PChain<double> c; c.init(&m, F); std::vector<double> Q((size_t)m.N * m.N), X((size_t)m.N * C), H((size_t)C * C);
    #pragma omp for schedule(dynamic, 1)
    for (int z = 0; z < n; z++) { memcpy(c.s.data(), conf + (size_t)z * L, L); if (!c.refresh()) { bad++; ol[z] = -INFINITY; osg[z] = 0; if (oe) oe[z] = NAN; continue; } ol[z] = c.logpsi(); osg[z] = c.sg;
      if (nF) { int N = m.N; for (int i = 0; i < N; i++) memcpy(&Q[(size_t)i * N], &c.Om[(size_t)i * c.D], sizeof(double) * N); gemm(0, 0, N, C, N, 1.0, Q.data(), N, c.Rm.data(), C, 0.0, X.data(), C); gemm(1, 0, C, C, N, 1.0, c.Rm.data(), C, X.data(), C, 0.0, H.data(), C);      // H = R^T Q R; d log Pf = 1/2 tr(Q R dF R^T)
        for (int f = 0; f < nF; f++) { const double* d = dF + (size_t)f * C * C; double v = 0; for (size_t q = 0; q < H.size(); q++) v -= H[q] * d[q]; O[(size_t)z * nF + f] = .5 * v; } }
      if (oe) { oe[z] = c.eloc(); if (RR) RR[z] = c.rr; } } }
  return bad; }
// peval2 with the derivatives of all tables as well: classes as in ceval, where cO now stands for F <- (1 + X) F (1 + X)^T; the nF pair directions follow at O[n][nP ...]
int peval3(const Pars* p, const double* F, int n, const int8_t* conf, double* ol, int* osg, int nP, const int* cb, const int* cf0, const int* cfm, const int* chop, const int* ckap, const int* cja, const int* cO, const float* gO, const int* cJ, int nF, const double* dF, float* O) {
  Model m; *(Pars*)&m = *p; m.prep(); scipy_openblas_set_num_threads64_(1); const int L = m.L, C = 2 * L, KB = m.KB, N = m.N, W = nP + nF; int bad = 0;
  #pragma omp parallel reduction(+ : bad)
  { PChain<double> c; c.init(&m, F); std::vector<double> Q_((size_t)N * N), X((size_t)N * C), H((size_t)C * C), T((size_t)N * C), Bk((size_t)N * C), G((size_t)C * C), g(nP + 1);
    #pragma omp for schedule(dynamic, 1)
    for (int z = 0; z < n; z++) {
      memcpy(c.s.data(), conf + (size_t)z * L, L); float* out = O + (size_t)z * W; if (!c.refresh()) { bad++; ol[z] = -INFINITY; osg[z] = 0; memset(out, 0, sizeof(float) * W); continue; } ol[z] = c.logpsi(); osg[z] = c.sg;
      std::fill(g.begin(), g.end(), 0.0); std::fill(Bk.begin(), Bk.end(), 0.0); double* o = g.data() + 1; const int8_t* s = c.s.data(); for (int k = 0; k < N; k++) for (int b = 0; b < C; b++) T[(size_t)k * C + b] = c.Om[(size_t)(N + b) * c.D + k];       // d log Pf = tr(dR T), T[k][b]
      for (int k = 0; k < N; k++) { int r = c.at[k], t = r / L, i = r - t * L, pr = s[i] == 3; const double* y = &T[(size_t)k * C];
        for (int d = 0; d < KB; d++) { int j = m.nbB[i * KB + d], a = t * L + j; double x = 0; for (int e = 0; e < ES; e++) x += c.E[(size_t)a * ES + e] * y[m.tg[a * ES + e]]; o[cb[d]] += x; if (d < 5) o[ckap[(d * 2 + pr) * 4 + c.st(s[j], t)]] += x; Bk[(size_t)k * C + a] = c.bel(d, pr, c.st(s[j], t)); } }
      gemm(1, 0, C, C, N, 1.0, Bk.data(), C, T.data(), C, 0.0, G.data(), C);       // G[a][b] = d log Pf / d E(a, b)
      for (int a = 0; a < C; a++) { const double *y = &G[(size_t)a * C], *E = &c.E[(size_t)a * ES]; const int* t = &m.tg[a * ES]; int cd = c.code[a / L][a % L], x = cd & 3; double D = E[0], v = 0; for (int e = 0; e < ES; e++) v += E[e] * y[t[e]];
        o[cf0[cd]] += v; o[cfm[cd]] += D * m.prof[a % L] * y[t[1]]; for (int d = 0; d < 4; d++) o[chop[(d * 4 + x) * 4 + (cd / PW[d + 1] & 3)]] += D * y[t[2 + d]]; }
      gemm(1, 0, C, C, N, 1.0, c.Rm.data(), C, T.data(), C, 0.0, H.data(), C); for (size_t q = 0; q < H.size(); q++) o[cO[q]] += gO[q] * H[q];
      for (int a = 0; a < L; a++) { o[cja[c.code[0][a]]] += 1; double x[3] = {(double)Q(s[a]), (double)Sz(s[a]), (double)Pd(s[a])}; for (int f = 0; f < 3; f++) if (x[f] != 0) { const int* cj = cJ + ((size_t)f * L + a) * L; for (int b = 0; b < L; b++) o[cj[b]] += 0.5 * x[f] * (f == 0 ? Q(s[b]) : f == 1 ? Sz(s[b]) : Pd(s[b])); } }
      for (int k = 0; k < nP; k++) out[k] = (float)o[k];
      if (nF) { for (int i = 0; i < N; i++) memcpy(&Q_[(size_t)i * N], &c.Om[(size_t)i * c.D], sizeof(double) * N); gemm(0, 0, N, C, N, 1.0, Q_.data(), N, c.Rm.data(), C, 0.0, X.data(), C); gemm(1, 0, C, C, N, 1.0, c.Rm.data(), C, X.data(), C, 0.0, H.data(), C);
        for (int f = 0; f < nF; f++) { const double* d = dF + (size_t)f * C * C; double v = 0; for (size_t q = 0; q < H.size(); q++) v -= H[q] * d[q]; out[nP + f] = (float)(.5 * v); } }
    } }
  return bad; }
}
