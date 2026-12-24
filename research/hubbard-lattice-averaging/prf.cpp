// Two-body response on paired conditioned circuits:  psi(x) = J(x) Pf[ R F R^T ] ( c0 + sum_k c_k f_k(x) ).
// f_k(x): two-electron operators on a site or a nearest-neighbour bond, placed inside the Pfaffian and divided by it (Wick contraction), split by the states of the two sites,
// with creators smoothed by g and annihilators by b over the free band; the paired form of the determinant response in research/hubbard-response (fast.cpp there).
// Contractions, with Q = (R F R^T)^-1:  <c+_a c_b> = [b F R^T Q R g]_ba,  <c+_a c+_a'> = -H_aa',  H = g R^T Q R g,  <c_b c_b'> = -A_bb',  A = b (F + F R^T Q R F^T) b,
//   <c+_1 c+_2 c_3 c_4> = H_12 A_34 - G_31 G_42 + G_41 G_32.   Without pairs (F of a determinant) A = 0 and the determinant form is recovered.
// The matrix Omega of ppf.cpp gets 4 L more columns, X = Omega u - (0, g) for the smoothed creators u = (R g, 0) and X = Omega w for the annihilators w = (0, b). A move changes them
// like every other column, X' = X + (Omega b)' K^-1 (b' X), and every contraction by (b' X_p)' K^-1 (b' X_q), so only the local ones are ever computed.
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
static const int NTOT=128;   // 0 oo,7 zz,14 xx,21 yy (7 each) | 28 ox(10) | 38 oz(6) | 44 n(10) 54 x(10) 64 z(6) | 70 hop(16) 86 hop*n_i(16) 102 hop*n_j(16) 118 pair hop(10)
static const int FL[4]={0,2,1,3};
static int EV[4][4],AS[4][4],OD[4][4]; static double OS[4][4];
static void tables(){ static bool done=false; if(done) return; auto kind=[](int x){return x==0?0:x==3?2:1;}; 
  for(int a=0;a<4;a++) for(int b=0;b<4;b++){ int p=kind(a),q=kind(b); bool same=a==b; int lo=std::min(p,q),hi=std::max(p,q);
      EV[a][b]= (p==1&&q==1)?(same?5:6): lo==0&&hi==0?0: lo==0&&hi==2?1: lo==2?2: lo==0?3:4;
      AS[a][b]= (p==1&&q==1)?(same?8:9): (p*3+q>4? p*3+q-1: p*3+q);
      double sa=a==1?1:a==2?-1:0,sb=b==1?1:b==2?-1:0; if(p==1&&q==1){ OD[a][b]=same?4:5; OS[a][b]=sb; } else if(q==1){ OD[a][b]=p==0?0:1; OS[a][b]=sb; } else if(p==1){ OD[a][b]=q==0?2:3; OS[a][b]=sa; } else { OD[a][b]=0; OS[a][b]=0; } }
  done=true; }
template <class R> struct WChain {
  double rr = 0;
  const Model* m; const double* F; int L, N, C, KB, D, DW, wd; std::vector<int8_t> s; std::vector<int> at, idx, slot, code[2]; std::vector<double> E, fq, fs, fp, Rm, A2, work; std::vector<R> Om, ob, ot, EY, BU; bool ca = false; std::vector<std::vector<std::pair<int, int>>> r5; std::vector<I> piv; double lj, lpf; int sg; Rng r; long acc = 0, prop = 0;
  int a, b, na, nb_, n; double dj, ratio; int nA, A[24], ncode[24]; double nE[24][ES], dE[24][ES]; std::vector<std::vector<std::pair<int, double>>> bl; double K[4 * RM * RM]; int nR, Rk[4], Rn[4]; bool mv[4];
  std::vector<double> Fd;
  std::vector<double> W, lam;                              // F = W D W^T: columns 2j, 2j+1 of W span pair j with D(2j, 2j+1) = -lam[j]
  void split() {
    std::vector<double> z(2 * (size_t)C * C); for (int c = 0; c < C; c++) for (int e = 0; e < C; e++) z[2 * ((size_t)e * C + c) + 1] = F[(size_t)c * C + e];      // i F, column by column
    I n_ = C, info, lw = -1, lr = -1, li = -1, iq; double wq[2], rq; std::vector<double> e(C); scipy_zheevd_64_("V", "L", &n_, z.data(), &n_, e.data(), wq, &lw, &rq, &lr, &iq, &li, &info, 1, 1); lw = (I)wq[0]; lr = (I)rq; li = iq; std::vector<double> w1(2 * lw), w2(lr); std::vector<I> w3(li);
    scipy_zheevd_64_("V", "L", &n_, z.data(), &n_, e.data(), w1.data(), &lw, w2.data(), &lr, w3.data(), &li, &info, 1, 1); W.assign((size_t)C * C, 0); lam.assign(L, 0);
    for (int j = 0; j < L; j++) { const double* v = &z[2 * (size_t)(C - 1 - j) * C]; lam[j] = e[C - 1 - j]; for (int c = 0; c < C; c++) { W[(size_t)c * C + 2 * j] = M_SQRT2 * v[2 * c]; W[(size_t)c * C + 2 * j + 1] = M_SQRT2 * v[2 * c + 1]; } } }
  void init(const Model* m_, const double* F_) { m = m_; F = F_; L = m->L; N = m->N; C = 2 * L; KB = m->KB; D = N + C; DW = D + 2 * C; s.assign(L, 0); at.assign(N, 0); idx.assign(C, -1); slot.assign((size_t)L * L, -1); for (int i = 0; i < L; i++) for (int d = 0; d < KB; d++) slot[(size_t)i * L + m->nbB[i * KB + d]] = d;
    split(); code[0].assign(L, 0); code[1] = code[0]; E.assign((size_t)C * ES, 0); fq.assign(L, 0); fs = fq; fp = fq; Om.assign((size_t)D * DW, 0); Rm.assign((size_t)N * C, 0); A2.assign((size_t)N * N, 0); piv.resize(N); bl.resize(2 * RM); ob.assign((size_t)2 * RM * DW, 0); ot = ob; EY.assign((size_t)C * DW, 0); BU = EY; r5.resize(L); for (int j = 0; j < L; j++) for (auto& e : m->rB[j]) if (e.second < 5) r5[j].push_back(e); }
  static int st(int x, int t) { return t ? SW[x] : x; }
  int star(int i, int t) const { int v = st(s[i], t); for (int d = 0; d < 4; d++) v += PW[d + 1] * st(s[m->nn[4 * i + d]], t); return v; }
  void erow(int c, int cd, double* e) const { double Dd = m->ef[cd]; e[0] = Dd; e[1] = Dd * m->prof[c % L] * m->fm[cd]; int x = cd & 3; for (int d = 0; d < 4; d++) e[2 + d] = Dd * m->sn[4 * (c % L) + d] * m->hop[(d * 4 + x) * 4 + (cd / PW[d + 1] & 3)]; }
  double bel(int i, int sl, int paired, int xj) const { return m->sB[i * KB + sl] * (m->b[sl] + (sl < 5 ? m->kap[(sl * 2 + paired) * 4 + xj] : 0.0)); }
  bool refresh() {
    int k = 0; std::fill(idx.begin(), idx.end(), -1); for (int c = 0; c < C; c++) if (s[c % L] >> (c / L) & 1) { if (k >= N) return false; at[k] = c; idx[c] = k++; } if (k != N) return false;
    lj = 0; for (int t = 0; t < 2; t++) for (int i = 0; i < L; i++) { code[t][i] = star(i, t); erow(t * L + i, code[t][i], &E[(size_t)(t * L + i) * ES]); if (!t) lj += m->ja[code[0][i]]; }
    std::fill(Rm.begin(), Rm.end(), 0.0); for (int q = 0; q < N; q++) { int c = at[q], t = c / L, i = c - t * L, pr = s[i] == 3; for (int d = 0; d < KB; d++) { int j = m->nbB[i * KB + d]; double x = bel(i, d, pr, st(s[j], t)); int o = t * L + j; for (int e = 0; e < ES; e++) Rm[(size_t)q * C + m->tg[o * ES + e]] += x * E[(size_t)o * ES + e]; } }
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
    for (int i = 0; i < N; i++) { for (int j = 0; j < N; j++) Om[(size_t)i * DW + j] = (R)(.5 * (Q[(size_t)i * N + j] - Q[(size_t)j * N + i])); for (int c = 0; c < C; c++) { double v = TT[(size_t)c * N + i]; Om[(size_t)(N + c) * DW + i] = (R)v; Om[(size_t)i * DW + N + c] = (R)-v; } }
    for (int c = 0; c < C; c++) for (int e = 0; e < C; e++) Om[(size_t)(N + c) * DW + N + e] = (R)(.5 * (G1[(size_t)c * C + e] - G1[(size_t)e * C + c]));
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
    for (int y = 0; y < nA; y++) { int c = A[y], t = c / L, j = c - t * L, xj = st(s[j], t); for (auto& e : m->rB[j]) { int i = e.first, k = idx[t * L + i]; if (k < 0 || isR(k)) continue; double x = bel(i, e.second, s[i] == 3, xj); if (x != 0) bl[y].push_back({k, x}); }
      for (int q = 0; q < nR; q++) if (Rn[q] / L == t) { int i = Rn[q] % L, d = slot[(size_t)i * L + j]; if (d >= 0) bl[y].push_back({Rk[q], bel(i, d, s[i] == 3, xj)}); }
      for (int e = 0; e < ES; e++) if (dE[y][e] != 0) bl[n + y].push_back({N + m->tg[c * ES + e], dE[y][e]}); }
    for (int y = 0; y < nC; y++) { int c = y / 2 * L + (y % 2 ? b : a), t = c / L, j = c - t * L, z = nA + y, o = st(old(j), t), w = st(s[j], t); for (int d = 0; d < 4; d++) { int i = m->nn[4 * j + d], k = idx[t * L + i]; if (i == a || i == b || k < 0) continue; int sl = 1; while (m->nbB[i * KB + sl] != j) sl++; int pr = s[i] == 3; double x = m->sB[i * KB + sl] * (m->kap[(sl * 2 + pr) * 4 + w] - m->kap[(sl * 2 + pr) * 4 + o]); if (x != 0) bl[z].push_back({k, x}); }
      for (int e = 0; e < ES; e++) bl[n + z].push_back({N + m->tg[c * ES + e], E[(size_t)c * ES + e]}); }
    for (int q = 0; q < nR; q++) { int z = nA + nC + q, t = Rn[q] / L, i = Rn[q] - t * L, pr = s[i] == 3, po = old(i) == 3, nd = mv[q] ? KB : 5; bl[z].push_back({Rk[q], 1.0}); for (int d = 0; d < nd; d++) { int j = m->nbB[i * KB + d], c = t * L + j; double x = bel(i, d, pr, st(s[j], t)); if (!mv[q]) x -= bel(i, d, po, st(old(j), t)); if (x != 0 && !(ca && nR < 2)) for (int e = 0; e < ES; e++) bl[n + z].push_back({N + m->tg[c * ES + e], x * E[(size_t)c * ES + e]}); } }        // a single row meets only itself, which gives zero
    s[a] = oa; s[b] = ob_; wd = ca ? DW : D;
    if (!ca) {
    for (int z = 0; z < 2 * n; z++) { R* o = &ob[(size_t)z * DW]; memset(o, 0, sizeof(R) * wd); for (auto& e : bl[z]) { const R f = (R)-e.second, *w = &Om[(size_t)e.first * DW];       // (Omega b)^T = -b^T Omega
        #pragma omp simd
        for (int q = 0; q < wd; q++) o[q] += f * w[q]; } }
    } else {                                              // inside eloc Omega is fixed: start from the products kept by cache()
      auto axpy = [&](R* o, double f_, const R* w) { const R f = (R)f_;
        #pragma omp simd
        for (int q = 0; q < wd; q++) o[q] += f * w[q]; };
      auto direct = [&](int z) { R* o = &ob[(size_t)z * DW]; memset(o, 0, sizeof(R) * wd); for (auto& e : bl[z]) axpy(o, -e.second, &Om[(size_t)e.first * DW]); };
      for (int y = 0; y < nA; y++) { const int c = A[y], t = c / L, j = c - t * L, xj = st(s2(j), t); R* o = &ob[(size_t)y * DW]; memcpy(o, &BU[(size_t)c * DW], sizeof(R) * DW);
        for (auto& e : r5[j]) { int k = idx[t * L + e.first]; if (k < 0 || isR(k)) continue; double x = m->sB[e.first * KB + e.second] * m->kap[(e.second * 2 + (s2(e.first) == 3)) * 4 + xj]; if (x != 0) axpy(o, -x, &Om[(size_t)k * DW]); }
        for (int q = 0; q < nR; q++) if (Rn[q] / L == t) { int d = slot[(size_t)(at[Rk[q]] % L) * L + j], i = Rn[q] % L, d2 = slot[(size_t)i * L + j]; double x = (d >= 0 ? m->sB[(size_t)(at[Rk[q]] % L) * KB + d] * m->b[d] : 0.0) - (d2 >= 0 ? bel(i, d2, s2(i) == 3, xj) : 0.0); if (x != 0) axpy(o, x, &Om[(size_t)Rk[q] * DW]); }
        direct(n + y); }
      for (int y = 0; y < nC; y++) { direct(nA + y); memcpy(&ob[(size_t)(n + nA + y) * DW], &EY[(size_t)(y / 2 * L + (y % 2 ? b : a)) * DW], sizeof(R) * DW); }
      for (int q = 0; q < nR; q++) { direct(nA + nC + q); if (!mv[q]) { direct(n + nA + nC + q); continue; } R* o = &ob[(size_t)(n + nA + nC + q) * DW]; memset(o, 0, sizeof(R) * wd); int t = Rn[q] / L, i = Rn[q] - t * L, pr = s2(i) == 3; for (int d = 0; d < KB; d++) { int j = m->nbB[i * KB + d]; double x = bel(i, d, pr, st(s2(j), t)); if (x != 0) axpy(o, x, &EY[(size_t)(t * L + j) * DW]); } }
    }
    for (int q = 0; q < nR; q++) if (mv[q]) ob[(size_t)(n + nA + nC + q) * DW + Rk[q]] += 1;                     // minus the old row: Omega (-R_k) = +1 on electron k, 0 elsewhere
    const int w = 2 * n; for (int q0 = 0; q0 < D; q0 += 16) for (int z = 0; z < w; z++) { const R* x = &ob[(size_t)z * DW]; for (int q = q0; q < std::min(D, q0 + 16); q++) ot[(size_t)q * w + z] = x[q]; }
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
    const int w = 2 * n; std::vector<double> Ki(K, K + (size_t)w * w); std::vector<R> X((size_t)w * DW), Kr((size_t)w * w); std::vector<I> pv(w); I nn_ = w, info, lw = 64 * w; std::vector<double> wk(lw); scipy_dgetrf_64_(&nn_, &nn_, Ki.data(), &nn_, pv.data(), &info); scipy_dgetri_64_(&nn_, Ki.data(), &nn_, pv.data(), wk.data(), &lw, &info);
    for (int q = 0; q < w * w; q++) Kr[q] = (R)Ki[q]; gemm(0, 0, w, DW, w, (R)1, Kr.data(), w, ob.data(), DW, (R)0, X.data(), DW);
    for (int x0 = 0; x0 < D; x0 += BL) { const int nx = std::min(BL, D - x0); gemm(1, 0, nx, DW - x0, w, (R)1, ob.data() + x0, DW, X.data() + x0, DW, (R)1, &Om[(size_t)x0 * DW + x0], DW);        // upper blocks only; the rest is minus the transpose
      for (int i = x0; i < x0 + nx; i++) { Om[(size_t)i * DW + i] = 0; for (int j = i + 1; j < D; j++) Om[(size_t)j * DW + i] = -Om[(size_t)i * DW + j]; } }
    for (int q = 0; q < nA; q++) memcpy(&E[(size_t)A[q] * ES], nE[q], sizeof(nE[q])); lpf += log(fabs(ratio)); if (ratio < 0) sg = -sg;
    for (int q = 0; q < nR; q++) if (mv[q]) idx[at[Rk[q]]] = -1; for (int q = 0; q < nR; q++) if (mv[q]) { idx[Rn[q]] = Rk[q]; at[Rk[q]] = Rn[q]; }
    auto upd = [&](const double* w, double* f, int xa, int xb) { if (xa) for (int j = 0; j < L; j++) f[j] += xa * w[(size_t)a * L + j]; if (xb) for (int j = 0; j < L; j++) f[j] += xb * w[(size_t)b * L + j]; };
    upd(m->w, fq.data(), ::Q(na) - ::Q(s[a]), ::Q(nb_) - ::Q(s[b])); upd(m->u, fs.data(), Sz(na) - Sz(s[a]), Sz(nb_) - Sz(s[b])); upd(m->v, fp.data(), Pd(na) - Pd(s[a]), Pd(nb_) - Pd(s[b])); lj += dj; s[a] = na; s[b] = nb_;
    for (int e = 0; e < 2; e++) { int i = e ? b : a; for (int t = 0; t < 2; t++) { code[t][i] = star(i, t); for (int d = 0; d < 4; d++) { int j = m->nn[4 * i + d]; code[t][j] = star(j, t); } } } }
  void sweep(double pswap, double pany) { for (int q = 0; q < L; q++) { double c = r.uni(); int i = r.below(L), j, x, y; if (c < pswap + pany) { j = c < pswap ? m->nn[4 * i + r.below(4)] : (i + 1 + r.below(L - 1)) % L; x = s[j]; y = s[i]; if (x == y) continue; } else { j = m->nn[4 * i + r.below(4)]; int bit = 1 + r.below(2); if (!((s[i] ^ s[j]) & bit)) continue; x = s[i] ^ bit; y = s[j] ^ bit; } prop++; double v = prepare(i, j, x, y); if (r.uni() < v * v) { accept(); acc++; } } }
  void cache() { wd = DW;      // minus Omega times every row of E and times every column of the outer hopping without its conditioned part
    std::fill(EY.begin(), EY.end(), (R)0); std::fill(BU.begin(), BU.end(), (R)0); auto axpy = [&](R* o, double f_, const R* w) { const R f = (R)f_;
      #pragma omp simd
      for (int q = 0; q < wd; q++) o[q] += f * w[q]; };
    for (int c = 0; c < C; c++) { for (int e = 0; e < ES; e++) { double x = E[(size_t)c * ES + e]; if (x != 0) axpy(&EY[(size_t)c * DW], -x, &Om[(size_t)(N + m->tg[c * ES + e]) * DW]); }
      int t = c / L; for (auto& e : m->rB[c - t * L]) { int k = idx[t * L + e.first]; if (k >= 0) axpy(&BU[(size_t)c * DW], -m->sB[e.first * KB + e.second] * m->b[e.second], &Om[(size_t)k * DW]); } } }
  double eloc() { cache(); ca = true; rr = 0; double e = 0; for (int i = 0; i < L; i++) if (s[i] == 3) e += m->U; for (int i = 0; i < L; i++) for (int d = 0; d < 4; d++) { int j = m->nn[4 * i + d]; for (int bit = 1; bit <= 2; bit++) if ((s[i] & bit) && !(s[j] & bit)) { double v = prepare(i, j, s[i] ^ bit, s[j] ^ bit); e -= v; rr += v * v; } }
    if (m->t2 != 0) for (int i = 0; i < L; i++) for (int d = 0; d < 4; d++) { int j = m->dg[4 * i + d]; for (int bit = 1; bit <= 2; bit++) if ((s[i] & bit) && !(s[j] & bit)) { double v = m->t2 * prepare(i, j, s[i] ^ bit, s[j] ^ bit); e -= v; rr += v * v; } }
    ca = false; return e; }
  double logpsi() const { return lpf + lj; }
};

struct RPar { int ns, nsh, ncl; const int *nbS, *shS, *ycl; const double *eta, *g, *b; };      // (L, ns) partner sites, slot 0 = the site itself; shS: shell of a slot, then the slot that leads back; class of a site; sign of the moment; filters (L, L)
struct RChain : WChain<double> {
  const RPar* p; int ns; double c0, cs, csn; std::vector<double> cft, G, H, A_, Gn, Hn, An, et, yt, Ki, Y; std::vector<I> pv; std::vector<double> wk;      // blocks of 4 per (site i, slot d -> j): G[2 c + a] = G[(j,c),(i,a)], H[2 a + b] = H[(i,a),(j,b)], A_[2 c + a] = A[(j,c),(i,a)]
  void start(const Model* m_, const double* F_, const RPar* p_, const double* coef, double c0_) {
    init(m_, F_); p = p_; ns = p->ns; c0 = c0_; tables(); G.assign(4 * L * ns, 0); H = G; A_ = G; Gn = G; Hn = G; An = G; et.resize((size_t)2 * C * 2 * RM); yt = et; Ki.resize(4 * RM * RM); Y.resize((size_t)2 * RM * 2 * C); pv.resize(2 * RM); wk.resize(64 * 2 * RM);
    cft.assign((size_t)p->ncl * p->nsh * 256, 0); static const int O[9] = {0, 7, 14, 21, 28, 38, 44, 54, 64};
    for (int y = 0; y < p->ncl; y++) for (int h = 0; h < p->nsh; h++) for (int a = 0; a < 4; a++) for (int b = 0; b < 4; b++) { const double* c = coef + (size_t)(y * p->nsh + h) * NTOT; double* o = &cft[(size_t)((y * p->nsh + h) * 16 + a * 4 + b) * 16]; for (int e = 0; e < 9; e++) o[e] = c[O[e] + (e < 4 ? EV[a][b] : (e == 5 || e == 8) ? OD[a][b] : AS[a][b])]; o[5] *= OS[a][b]; o[8] *= OS[a][b]; if (h) { for (int q = 0; q < 2; q++) { int t = q ? FL[a] * 4 + FL[b] : a * 4 + b; o[9 + 3 * q] = c[70 + t]; o[10 + 3 * q] = c[86 + t]; o[11 + 3 * q] = c[102 + t]; } o[15] = c[118 + AS[a][b]]; } } }
  // the 16 numbers of one bond, in the order of cft
  inline void bond(const double* Gm, const double* Hm, const double* Am, int i, int d, double* v) const {
    const double* E_ = p->eta; const int j = p->nbS[i * ns + d], bk = p->shS[ns + d]; const double *g0 = Gm + 4 * i * ns, *h = Gm + 4 * j * ns, *B = Gm + 4 * (i * ns + d), *A = Gm + 4 * (j * ns + bk), *x = Hm + 4 * (i * ns + d), *y = Am + 4 * (i * ns + d), *xi_ = Hm + 4 * i * ns, *yj_ = Am + 4 * j * ns;
    const double ni = g0[0] + g0[3], zi = g0[0] - g0[3], xi = E_[i] * (g0[2] + g0[1]), yi = E_[i] * (g0[2] - g0[1]), nj = h[0] + h[3], zj = h[0] - h[3], xj = E_[j] * (h[2] + h[1]), yj = E_[j] * (h[2] - h[1]), ej = E_[j], ee = E_[i] * ej;
    const double p0 = A[0] * B[0] - x[0] * y[0], p1 = A[1] * B[2] - x[1] * y[2], p2 = A[2] * B[1] - x[2] * y[1], p3 = A[3] * B[3] - x[3] * y[3], q0 = A[3] * B[0] - x[1] * y[1], q1 = A[2] * B[2] - x[0] * y[3], q2 = A[1] * B[1] - x[3] * y[0], q3 = A[0] * B[3] - x[2] * y[2];
    v[0] = ni * nj - (p0 + p1 + p2 + p3); v[1] = zi * zj - (p0 - p1 - p2 + p3); v[2] = xi * xj - ee * (q0 + q1 + q2 + q3); v[3] = -yi * yj - ee * (q0 - q1 - q2 + q3);
    v[4] = ni * xj - ej * (A[1] * B[0] - x[1] * y[0] + A[0] * B[2] - x[0] * y[2] + A[3] * B[1] - x[3] * y[1] + A[2] * B[3] - x[2] * y[3]); v[5] = ni * zj - (p0 - p1 + p2 - p3); v[6] = ni; v[7] = xi; v[8] = zi;
    if (d) for (int a = 0; a < 2; a++) { const int b = 1 - a; const double hp = B[3 * a]; v[9 + 3 * a] = hp; v[10 + 3 * a] = hp * g0[3 * b] - g0[2 * b + a] * B[2 * a + b] - xi_[2 * a + b] * y[2 * a + b]; v[11 + 3 * a] = hp * h[3 * b] - B[2 * b + a] * h[2 * a + b] + x[2 * a + b] * yj_[2 * b + a]; }
    if (d) v[15] = B[0] * B[3] - B[2] * B[1] + xi_[1] * yj_[2]; else for (int e = 9; e < 16; e++) v[e] = 0; }
  double contract(const double* Gm, const double* Hm, const double* Am) const { double z = 0, v[16]; for (int i = 0; i < L; i++) for (int d = 0; d < ns; d++) { const int j = p->nbS[i * ns + d]; bond(Gm, Hm, Am, i, d, v); const double* c = &cft[(size_t)((p->ycl[i] * p->nsh + p->shS[d]) * 16 + s[i] * 4 + s[j]) * 16]; for (int e = 0; e < 16; e++) z += c[e] * v[e]; } return z; }
  void scatter(const double* Gm, const double* Hm, const double* Am, double* f) const { memset(f, 0, sizeof(double) * p->ncl * p->nsh * NTOT); double v[16]; for (int i = 0; i < L; i++) for (int d = 0; d < ns; d++) { const int j = p->nbS[i * ns + d], si = s[i], sj = s[j], ev = EV[si][sj], as = AS[si][sj], od = OD[si][sj]; bond(Gm, Hm, Am, i, d, v); double* o = f + (size_t)(p->ycl[i] * p->nsh + p->shS[d]) * NTOT; const double os = OS[si][sj];
      o[ev] += v[0]; o[7 + ev] += v[1]; o[14 + ev] += v[2]; o[21 + ev] += v[3]; o[28 + as] += v[4]; o[38 + od] += os * v[5]; o[44 + as] += v[6]; o[54 + as] += v[7]; o[64 + od] += os * v[8]; if (d) { for (int q = 0; q < 2; q++) { int t = q ? FL[si] * 4 + FL[sj] : si * 4 + sj; o[70 + t] += v[9 + 3 * q]; o[86 + t] += v[10 + 3 * q]; o[102 + t] += v[11 + 3 * q]; } o[118 + as] += v[15]; } } }
  double sB(int i, int j) const { return m->sB[i * KB + slot[(size_t)i * L + j]]; }      // across an antiperiodic edge the partner's operators carry the sign
  bool rebuild() { if (!refresh()) return false; static thread_local std::vector<double> Rg, X, Z; Rg.assign((size_t)N * C, 0); X.resize((size_t)D * C); Z.resize((size_t)D * C);
    for (int t = 0; t < 2; t++) gemm(0, 0, N, L, L, 1.0, Rm.data() + t * L, C, p->g, L, 0.0, Rg.data() + t * L, C);
    gemm(0, 0, D, C, N, 1.0, Om.data(), DW, Rg.data(), C, 0.0, X.data(), C); for (int t = 0; t < 2; t++) gemm(0, 0, D, L, L, 1.0, Om.data() + N + t * L, DW, p->b, L, 0.0, Z.data() + t * L, C);      // g and b are symmetric
    for (int i = 0; i < L; i++) for (int d = 0; d < ns; d++) { const int j = p->nbS[i * ns + d]; const double sg_ = sB(i, j); for (int x = 0; x < 2; x++) for (int y = 0; y < 2; y++) { double u = 0, v = 0, w = 0; const double* bb = p->b + (size_t)j * L; for (int k = 0; k < N; k++) u += Rg[(size_t)k * C + x * L + i] * X[(size_t)k * C + y * L + j]; for (int o = 0; o < L; o++) { v += bb[o] * X[(size_t)(N + x * L + o) * C + y * L + i]; w += bb[o] * Z[(size_t)(N + x * L + o) * C + y * L + i]; } int q = 4 * (i * ns + d) + 2 * x + y; H[q] = u * sg_; G[q] = v * sg_; A_[q] = w * sg_; } }
    for (int t = 0; t < 2; t++) for (int o = 0; o < L; o++) for (int a = 0; a < L; a++) X[(size_t)(N + t * L + o) * C + t * L + a] -= p->g[(size_t)o * L + a];
    for (int q = 0; q < D; q++) { memcpy(&Om[(size_t)q * DW + D], &X[(size_t)q * C], sizeof(double) * C); memcpy(&Om[(size_t)q * DW + D + C], &Z[(size_t)q * C], sizeof(double) * C); }
    cs = contract(G.data(), H.data(), A_.data()); return true; }
  // c0 + c . f at the configuration of the last prepare()
  void blocks() { const int w = 2 * n, C2 = 2 * C; if (!ca) for (int z = 0; z < w; z++) { double* o = &ob[(size_t)z * DW + D]; memset(o, 0, sizeof(double) * C2); for (auto& e : bl[z]) { const double f = -e.second, *x = &Om[(size_t)e.first * DW + D];
        #pragma omp simd
        for (int q = 0; q < C2; q++) o[q] += f * x[q]; } }
    memcpy(Ki.data(), K, sizeof(double) * w * w); I nn = w, info, lw = wk.size(); scipy_dgetrf_64_(&nn, &nn, Ki.data(), &nn, pv.data(), &info); scipy_dgetri_64_(&nn, Ki.data(), &nn, pv.data(), wk.data(), &lw, &info);
    gemm(0, 0, w, C2, w, 1.0, Ki.data(), w, &ob[D], DW, 0.0, Y.data(), C2); for (int q0 = 0; q0 < C2; q0 += 16) for (int z = 0; z < w; z++) { const double *x = &ob[(size_t)z * DW + D], *y = &Y[(size_t)z * C2]; for (int q = q0; q < std::min(C2, q0 + 16); q++) { et[(size_t)q * w + z] = x[q]; yt[(size_t)q * w + z] = y[q]; } }
    auto dot = [&](int a, int b) { const double *x = &et[(size_t)a * w], *y = &yt[(size_t)b * w]; double v = 0;
      #pragma omp simd reduction(+ : v)
      for (int z = 0; z < w; z++) v += x[z] * y[z]; return v; };
    for (int i = 0; i < L; i++) for (int d = 0; d < ns; d++) { const int j = p->nbS[i * ns + d], o = 4 * (i * ns + d); const double sg_ = sB(i, j); for (int x = 0; x < 2; x++) for (int y = 0; y < 2; y++) { const int q = o + 2 * x + y; Gn[q] = G[q] + sg_ * dot(C + x * L + j, y * L + i); Hn[q] = H[q] + sg_ * dot(x * L + i, y * L + j); An[q] = A_[q] + sg_ * dot(C + x * L + j, C + y * L + i); } } }
  double factor() { blocks(); int oa = s[a], o2 = s[b]; s[a] = na; s[b] = nb_; csn = contract(Gn.data(), Hn.data(), An.data()); s[a] = oa; s[b] = o2; return c0 + csn; }
  void take() { accept(); G.swap(Gn); H.swap(Hn); A_.swap(An); cs = csn; }
  template <class T> void moves(T f) { cache(); ca = true; for (int i = 0; i < L; i++) for (int d = 0; d < (m->t2 != 0 ? 8 : 4); d++) { int j = d < 4 ? m->nn[4 * i + d] : m->dg[4 * i + d - 4]; for (int bit = 1; bit <= 2; bit++) if ((s[i] & bit) && !(s[j] & bit)) { double v = prepare(i, j, s[i] ^ bit, s[j] ^ bit); if (v != 0) f(d < 4 ? v * m->sn[4 * i + d] : v * m->t2 * m->sd[4 * i + d - 4]); } } ca = false; }
  double energy() { double e = 0; for (int i = 0; i < L; i++) if (s[i] == 3) e += m->U; moves([&](double v) { e -= v * factor() / (c0 + cs); }); return e; }
};
extern "C" {
int wrun(const Pars* q, const double* F, const RPar* rp, const double* coef, double c0, int nc, int8_t* conf, uint64_t* rng, int burn, int ns, int thin, double pswap, double pany, int every, int8_t* oc, double* oe, double* ol, double* info) {
  Model m; *(Pars*)&m = *q; m.prep(); scipy_openblas_set_num_threads64_(1); int L = m.L, bad = 0; double worst = 0; long A = 0, Pr = 0;
  #pragma omp parallel reduction(+ : bad, A, Pr) reduction(max : worst)
  { RChain c; c.start(&m, F, rp, coef, c0);
    #pragma omp for schedule(dynamic, 1)
    for (int z = 0; z < nc; z++) { memcpy(c.s.data(), conf + (size_t)z * L, L); memcpy(c.r.s, rng + 4 * z, 32); if (!c.rebuild()) { bad++; continue; } int since = 0;
      auto sweep = [&]() { for (int it = 0; it < L; it++) { double u = c.r.uni(); int i = c.r.below(L), j, x, y; if (u < pswap + pany) { j = u < pswap ? m.nn[4 * i + c.r.below(4)] : (i + 1 + c.r.below(L - 1)) % L; x = c.s[j]; y = c.s[i]; if (x == y) continue; } else { j = m.nn[4 * i + c.r.below(4)]; int bit = 1 + c.r.below(2); if (!((c.s[i] ^ c.s[j]) & bit)) continue; x = c.s[i] ^ bit; y = c.s[j] ^ bit; }
          Pr++; double v = c.prepare(i, j, x, y); if (!(c.r.uni() < v * v)) continue; double f = c.factor() / (c.c0 + c.cs); if (!(c.r.uni() < f * f)) continue; A++; c.take(); if (++since >= every) { double l = c.logpsi() + log(fabs(c.c0 + c.cs)); if (!c.rebuild()) { bad++; return; } since = 0; worst = std::max(worst, fabs(l - c.logpsi() - log(fabs(c.c0 + c.cs)))); } } };
      for (int t = 0; t < burn; t++) sweep(); for (int t = 0; t < ns; t++) { for (int y = 0; y < thin; y++) sweep(); size_t o = (size_t)t * nc + z; if (oc) memcpy(oc + o * L, c.s.data(), L); if (ol) ol[o] = c.logpsi() + log(fabs(c.c0 + c.cs)); if (oe) oe[o] = c.energy(); }
      memcpy(conf + (size_t)z * L, c.s.data(), L); memcpy(rng + 4 * z, c.r.s, 32); } }
  info[0] = Pr ? (double)A / Pr : 0; info[1] = worst; info[2] = bad; return bad; }
// features at x; fh (optional): sum over x' of H(x, x') psi0(x') / psi0(x) f(x'), diagonal included; e0: local energy of psi0 alone; l0, sg: log |psi0| and its sign
int wfeat(const Pars* q, const double* F, const RPar* rp, int n, const int8_t* conf, double* f0, double* fh, double* e0, double* l0, int* sg) {
  Model m; *(Pars*)&m = *q; m.prep(); scipy_openblas_set_num_threads64_(1); const int L = m.L, W = rp->ncl * rp->nsh * NTOT; int bad = 0; std::vector<double> zero(W, 0.0);
  #pragma omp parallel reduction(+ : bad)
  { RChain c; c.start(&m, F, rp, zero.data(), 1.0); std::vector<double> f(W);
    #pragma omp for schedule(dynamic, 1)
    for (int z = 0; z < n; z++) { memcpy(c.s.data(), conf + (size_t)z * L, L); if (!c.rebuild()) { bad++; continue; } double* o = f0 + (size_t)z * W; c.scatter(c.G.data(), c.H.data(), c.A_.data(), o); l0[z] = c.logpsi(); sg[z] = c.sg; if (!fh) continue; double* h = fh + (size_t)z * W; double e = 0; for (int i = 0; i < L; i++) if (c.s[i] == 3) e += m.U; for (int k = 0; k < W; k++) h[k] = e * o[k];
      c.moves([&](double v) { c.blocks(); int oa = c.s[c.a], o2 = c.s[c.b]; c.s[c.a] = c.na; c.s[c.b] = c.nb_; c.scatter(c.Gn.data(), c.Hn.data(), c.An.data(), f.data()); c.s[c.a] = oa; c.s[c.b] = o2; e -= v; for (int k = 0; k < W; k++) h[k] -= v * f[k]; }); e0[z] = e; } }
  return bad; }
}
// psi = psi0 (c0 + c . f): log |psi|, its sign and, if e is given, the local energy
extern "C" int wval(const Pars* q, const double* F, const RPar* rp, const double* coef, double c0, int n, const int8_t* conf, double* e, double* l, int* sg) {
  Model m; *(Pars*)&m = *q; m.prep(); scipy_openblas_set_num_threads64_(1); const int L = m.L; int bad = 0;
  #pragma omp parallel reduction(+ : bad)
  { RChain c; c.start(&m, F, rp, coef, c0);
    #pragma omp for schedule(dynamic, 1)
    for (int z = 0; z < n; z++) { memcpy(c.s.data(), conf + (size_t)z * L, L); if (!c.rebuild()) { bad++; continue; } const double v = c.c0 + c.cs; l[z] = c.logpsi() + log(fabs(v)); sg[z] = v < 0 ? -c.sg : c.sg; if (e) e[z] = c.energy(); } }
  return bad; }
