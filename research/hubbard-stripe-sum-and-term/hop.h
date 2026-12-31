// The local energy of the plain paired state, about three times faster than eloc() of prf.cpp: hop() is the amplitude ratio of ONE moved electron from tables made once per configuration by cache2().
// A changed column of the outer hopping is its unconditioned part, whose products are in the tables, plus a short list, so that Omega is needed at about 50 rows instead of all N + 2 L.
// Same numbers as prepare() to about 1e-12. Include after prf.cpp.
template <class R> struct PChain {
  double rr = 0;
  const Model* m; const double* F; int L, N, C, KB, D; std::vector<int8_t> s; std::vector<int> at, idx, slot, code[2]; std::vector<double> E, fq, fs, fp, Rm, A2, work; std::vector<R> Om, ob, ot, EY, BU; bool ca = false; std::vector<std::vector<std::pair<int, int>>> r5; std::vector<I> piv; double lj, lpf; int sg; Rng r; long acc = 0, prop = 0;
  int a, b, na, nb_, n; double dj, ratio; int nA, A[24], ncode[24]; double nE[24][ES], dE[24][ES]; std::vector<std::vector<std::pair<int, double>>> bl; double K[4 * RM * RM]; int nR, Rk[4], Rn[4]; bool mv[4];
  std::vector<double> Fd; std::vector<int> pos, rows; std::vector<R> OmS;
  void init(const Model* m_, const double* F_) { m = m_; F = F_; L = m->L; N = m->N; C = 2 * L; KB = m->KB; D = N + C; s.assign(L, 0); at.assign(N, 0); idx.assign(C, -1); slot.assign((size_t)L * L, -1); for (int i = 0; i < L; i++) for (int d = 0; d < KB; d++) slot[(size_t)i * L + m->nbB[i * KB + d]] = d;
    code[0].assign(L, 0); code[1] = code[0]; E.assign((size_t)C * ES, 0); fq.assign(L, 0); fs = fq; fp = fq; Om.assign((size_t)D * D, 0); Rm.assign((size_t)N * C, 0); A2.assign((size_t)N * N, 0); piv.resize(N); bl.resize(2 * RM); ob.assign((size_t)2 * RM * D, 0); ot = ob; EY.assign((size_t)C * D, 0); BU = EY; r5.resize(L); for (int j = 0; j < L; j++) for (auto& e : m->rB[j]) if (e.second < 5) r5[j].push_back(e); }
  static int st(int x, int t) { return t ? SW[x] : x; }
  int star(int i, int t) const { int v = st(s[i], t); for (int d = 0; d < 4; d++) v += PW[d + 1] * st(s[m->nn[4 * i + d]], t); return v; }
  void erow(int c, int cd, double* e) const { double Dd = m->ef[cd]; e[0] = Dd; e[1] = Dd * m->prof[c % L] * m->fm[cd]; int x = cd & 3; for (int d = 0; d < 4; d++) e[2 + d] = Dd * m->sn[4 * (c % L) + d] * m->hop[(d * 4 + x) * 4 + (cd / PW[d + 1] & 3)]; }
  double bel(int i, int sl, int paired, int xj) const { return m->sB[i * KB + sl] * (m->b[sl] + (sl < 5 ? m->kap[(sl * 2 + paired) * 4 + xj] : 0.0)); }
  bool refresh() {
    int k = 0; std::fill(idx.begin(), idx.end(), -1); for (int c = 0; c < C; c++) if (s[c % L] >> (c / L) & 1) { if (k >= N) return false; at[k] = c; idx[c] = k++; } if (k != N) return false;
    lj = 0; for (int t = 0; t < 2; t++) for (int i = 0; i < L; i++) { code[t][i] = star(i, t); erow(t * L + i, code[t][i], &E[(size_t)(t * L + i) * ES]); if (!t) lj += m->ja[code[0][i]]; }
    std::fill(Rm.begin(), Rm.end(), 0.0); for (int q = 0; q < N; q++) { int c = at[q], t = c / L, i = c - t * L, pr = s[i] == 3; for (int d = 0; d < KB; d++) { int j = m->nbB[i * KB + d]; double x = bel(i, d, pr, st(s[j], t)); int o = t * L + j; for (int e = 0; e < ES; e++) Rm[(size_t)q * C + m->tg[o * ES + e]] += x * E[(size_t)o * ES + e]; } }
    std::vector<double> ZT((size_t)N * C), Q((size_t)N * N); gemm(0, 1, N, C, C, 1.0, Rm.data(), C, F, C, 0.0, ZT.data(), C);      // ZT = (F R^T)^T
    gemm(0, 1, N, N, C, 1.0, Rm.data(), C, ZT.data(), C, 0.0, A2.data(), N); for (int i = 0; i < N; i++) for (int j = 0; j <= i; j++) { double v = .5 * (A2[(size_t)i * N + j] - A2[(size_t)j * N + i]); A2[(size_t)i * N + j] = v; A2[(size_t)j * N + i] = -v; } Q = A2;
    pfaff(A2.data(), N, &lpf, &sg); if (!sg) return false;
    I n_ = N, info; if (work.size() < 64 * (size_t)N) work.resize(64 * (size_t)N); I lw = work.size(); scipy_dgetrf_64_(&n_, &n_, Q.data(), &n_, piv.data(), &info); if (info) return false; scipy_dgetri_64_(&n_, Q.data(), &n_, piv.data(), work.data(), &lw, &info); if (info) return false;
    std::vector<double> TT((size_t)N * C), G((size_t)C * C); gemm(1, 0, N, C, N, 1.0, Q.data(), N, ZT.data(), C, 0.0, TT.data(), C);     // (Z Q)^T = Q^T Z^T; LAPACK and C order agree for the inverse
    gemm(1, 0, C, C, N, 1.0, TT.data(), C, ZT.data(), C, 0.0, G.data(), C);
    for (int i = 0; i < N; i++) { for (int j = 0; j < N; j++) Om[(size_t)i * D + j] = (R)(.5 * (Q[(size_t)i * N + j] - Q[(size_t)j * N + i])); for (int c = 0; c < C; c++) { double v = TT[(size_t)i * C + c]; Om[(size_t)(N + c) * D + i] = (R)v; Om[(size_t)i * D + N + c] = (R)-v; } }
    for (int c = 0; c < C; c++) for (int e = 0; e < C; e++) Om[(size_t)(N + c) * D + N + e] = (R)(F[(size_t)c * C + e] + .5 * (G[(size_t)c * C + e] - G[(size_t)e * C + c]));
    for (int i = 0; i < L; i++) { double x = 0, y = 0, p = 0; const double *w = m->w + (size_t)i * L, *u = m->u + (size_t)i * L, *v = m->v + (size_t)i * L; for (int j = 0; j < L; j++) { x += w[j] * ::Q(s[j]); y += u[j] * Sz(s[j]); p += v[j] * Pd(s[j]); } fq[i] = x; fs[i] = y; fp[i] = p; lj += 0.5 * (x * ::Q(s[i]) + y * Sz(s[i]) + p * Pd(s[i])); }
    return true; }
  alignas(64) R KR[4 * RM * RM], PM[(2 * RM + 16) * (2 * RM + 16)]; long slow = 0;
  double hop(int a_, int b_, int na_, int nb2) {
    a = a_; b = b_; na = na_; nb_ = nb2; const int oa = s[a], ob_ = s[b];
    auto quad = [&](const double* w, const double* f, int xa, int xb) { return xa * f[a] + xb * f[b] + 0.5 * (xa * xa * w[(size_t)a * L + a] + xb * xb * w[(size_t)b * L + b]) + xa * xb * w[(size_t)a * L + b]; };
    dj = quad(m->w, fq.data(), ::Q(na) - ::Q(oa), ::Q(nb2) - ::Q(ob_)) + quad(m->u, fs.data(), Sz(na) - Sz(oa), Sz(nb2) - Sz(ob_)) + quad(m->v, fp.data(), Pd(na) - Pd(oa), Pd(nb2) - Pd(ob_));
    int sites[10], ns = 0; auto add = [&](int i) { for (int q = 0; q < ns; q++) if (sites[q] == i) return; sites[ns++] = i; }; add(a); add(b); for (int d = 0; d < 4; d++) { add(m->nn[4 * a + d]); add(m->nn[4 * b + d]); }
    auto s2 = [&](int i) { return i == a ? na_ : i == b ? nb2 : (int)s[i]; };
    auto old = [&](int i) { return i == a ? oa : i == b ? ob_ : (int)s[i]; }; s[a] = na; s[b] = nb2; nA = 0;
    for (int q = 0; q < ns; q++) for (int t = 0; t < 2; t++) { int i = sites[q], c = t * L + i, cd = star(i, t); if (!t) dj += m->ja[cd] - m->ja[code[0][i]]; const double* o = &E[(size_t)c * ES]; bool ch = false; erow(c, cd, nE[nA]); for (int e = 0; e < ES; e++) { dE[nA][e] = nE[nA][e] - o[e]; if (fabs(dE[nA][e]) > 1e-14) ch = true; } if (ch) { A[nA] = c; ncode[nA++] = cd; } }
    nR = 0; for (int t = 0; t < 2; t++) { bool a0 = oa >> t & 1, a1 = na >> t & 1, b0 = ob_ >> t & 1, b1 = nb2 >> t & 1; if (a0 != a1) { Rk[nR] = idx[t * L + (a0 ? a : b)]; Rn[nR] = t * L + (a0 ? b : a); mv[nR++] = true; } else if (m->hask) { if (a0 && a1) { Rk[nR] = idx[t * L + a]; Rn[nR] = t * L + a; mv[nR++] = false; } if (b0 && b1) { Rk[nR] = idx[t * L + b]; Rn[nR] = t * L + b; mv[nR++] = false; } } }
    auto isR = [&](int k) { for (int q = 0; q < nR; q++) if (Rk[q] == k) return true; return false; };

    // Ratio for one moved electron with the products of cache2(). A column of U for a changed spin orbital is the column of the unconditioned hopping (B0) plus a short
    // list, so its products with the others come from tables; all other lists are short, and Omega is only read at their rows.
    const int nC = m->hask ? 4 : 0; n = nA + nC + nR; const int w = 2 * n, far = n + nA + nC; for (int z = 0; z < w; z++) bl[z].clear();
    if (pos.empty()) { pos.assign(D, -1); OmS.resize((size_t)D * (D + 16)); } rows.clear(); auto id = [&](int r) { if (pos[r] < 0) { pos[r] = rows.size(); rows.push_back(r); } return pos[r]; };
    double b0r[24][4]; int lc[64]; double lx[64]; int nl = 0, qm = -1;
    for (int q = 0; q < nR; q++) id(Rk[q]);
    for (int y = 0; y < nA; y++) { const int c = A[y], t = c / L, j = c - t * L, xj = st(s[j], t); for (auto& e : r5[j]) { int k = idx[t * L + e.first]; if (k < 0 || isR(k)) continue; double x = m->sB[e.first * KB + e.second] * m->kap[(e.second * 2 + (s[e.first] == 3)) * 4 + xj]; if (x != 0) bl[y].push_back({id(k), x}); }
      for (int q = 0; q < nR; q++) { b0r[y][q] = 0; if (Rn[q] / L != t) continue; int io = at[Rk[q]] % L, d = slot[(size_t)io * L + j], i = Rn[q] % L, d2 = slot[(size_t)i * L + j]; if (d >= 0) b0r[y][q] = m->sB[(size_t)io * KB + d] * m->b[d]; double x = (d2 >= 0 ? bel(i, d2, s[i] == 3, xj) : 0.0) - b0r[y][q]; if (x != 0) bl[y].push_back({id(Rk[q]), x}); }
      for (int e = 0; e < ES; e++) if (dE[y][e] != 0) bl[n + y].push_back({id(N + m->tg[c * ES + e]), dE[y][e]}); }
    for (int y = 0; y < nC; y++) { int c = y / 2 * L + (y % 2 ? b : a), t = c / L, j = c - t * L, z = nA + y, o = st(old(j), t), v = st(s[j], t); for (int d = 0; d < 4; d++) { int i = m->nn[4 * j + d], k = idx[t * L + i]; if (i == a || i == b || k < 0) continue; int sl = 1; while (m->nbB[i * KB + sl] != j) sl++; int pr = s[i] == 3; double x = m->sB[i * KB + sl] * (m->kap[(sl * 2 + pr) * 4 + v] - m->kap[(sl * 2 + pr) * 4 + o]); if (x != 0) bl[z].push_back({id(k), x}); }
      for (int e = 0; e < ES; e++) bl[n + z].push_back({id(N + m->tg[c * ES + e]), E[(size_t)c * ES + e]}); }
    for (int q = 0; q < nR; q++) { int z = nA + nC + q, t = Rn[q] / L, i = Rn[q] - t * L, pr = s[i] == 3, po = old(i) == 3; bl[z].push_back({id(Rk[q]), 1.0}); if (mv[q]) { qm = q; for (int d = 0; d < KB; d++) { int j = m->nbB[i * KB + d]; double x = bel(i, d, pr, st(s[j], t)); if (x != 0) { lc[nl] = t * L + j; lx[nl++] = x; } } }
      else for (int d = 0; d < 5; d++) { int j = m->nbB[i * KB + d], c = t * L + j; double x = bel(i, d, pr, st(s[j], t)) - bel(i, d, po, st(old(j), t)); if (x != 0) for (int e = 0; e < ES; e++) bl[n + z].push_back({id(N + m->tg[c * ES + e]), x * E[(size_t)c * ES + e]}); } }
    s[a] = oa; s[b] = ob_;
    const int M = rows.size(), W = (M + 7) / 8 * 8; const int* rw = rows.data(); R *ox = ob.data(); auto take = [&](R* o, const R* from) {
      #pragma omp simd
      for (int q = 0; q < M; q++) o[q] = from[rw[q]]; for (int q = M; q < W; q++) o[q] = 0; };
    for (int r = 0; r < M; r++) take(&OmS[(size_t)r * W], &Om[(size_t)rw[r] * D]);
    auto axpy = [&](R* o, double f_, const R* v) { const R f = (R)f_;
      #pragma omp simd
      for (int q = 0; q < W; q++) o[q] += f * v[q]; };
    for (int z = 0; z < w; z++) { R* o = ox + (size_t)z * W; const bool lng = z == n + nA + nC + qm; if (z < nA) take(o, &BU[(size_t)A[z] * D]); else memset(o, 0, sizeof(R) * W);
      if (lng) { for (int l = 0; l < nl; l++) { const R f = (R)lx[l], *v = &EY[(size_t)lc[l] * D];
          #pragma omp simd
          for (int q = 0; q < M; q++) o[q] += f * v[rw[q]]; } o[pos[Rk[qm]]] += 1; }
      else if (z >= n + nA && z < far) { int y = z - n - nA; take(o, &EY[(size_t)(y / 2 * L + (y % 2 ? b : a)) * D]); }
      else for (auto& e : bl[z]) axpy(o, -e.second, &OmS[(size_t)e.first * W]); }
    for (int q0 = 0; q0 < W; q0 += 16) for (int z = 0; z < w; z++) { const R* x = ox + (size_t)z * W; for (int q = q0; q < std::min(W, q0 + 16); q++) ot[(size_t)q * w + z] = x[q]; }
    const int zl = far + qm; R* Kr = KR; auto rowk = [&](int y, int z1) { R* k = Kr + y * w; for (int z = 0; z < z1; z++) k[z] = 0; for (auto& e : bl[y]) { const R *x = &ot[(size_t)e.first * w], f = (R)e.second;
      #pragma omp simd
      for (int z = 0; z < z1; z++) k[z] += f * x[z]; } };
    for (int y = 0; y < w; y++) if (y != zl) rowk(y, w);                       // for y < nA: the short part only
    for (int y = 0; y < nA; y++) { const R *g = &BB[(size_t)A[y] * C], *h = &BE[(size_t)A[y] * C], *bu = &BU[(size_t)A[y] * D]; R* k = Kr + y * w;
      for (int z = y + 1; z < nA; z++) { R v = g[A[z]]; for (auto& e : bl[z]) v -= (R)e.second * bu[rw[e.first]]; k[z] += v; }
      double v = b0r[y][qm]; for (int l = 0; l < nl; l++) v += lx[l] * h[lc[l]]; k[zl] += (R)v; }
    for (int r : rows) pos[r] = -1;
    // K(y, z) is right for every y >= nA except the row zl, and for y < nA with z > y in the first block or z = zl. The pairs (z, n + z) are put side by side: K is near J there
    const int w8 = (w + 15) / 16 * 16; R* Pm = PM; auto el = [&](int y, int z) { return y == zl ? -Kr[z * w + y] : z == zl ? Kr[y * w + z] : y < nA ? (z < nA ? (y < z ? Kr[y * w + z] : -Kr[z * w + y]) : -Kr[z * w + y]) : Kr[y * w + z]; };
    int pm[2 * RM], np = 0; for (int z = nA; z < n; z++) if (z != nA + nC + qm) { pm[np++] = z; pm[np++] = n + z; } const int p0 = np; for (int z = 0; z < nA; z++) { pm[np++] = n + z; pm[np++] = z; } pm[np++] = nA + nC + qm; pm[np++] = zl;      // so that nearly every element above the diagonal is there already
    for (int i = 0; i < w; i++) { const R* k = Kr + pm[i] * w; R* o = Pm + i * w8;
      #pragma omp simd
      for (int j = i + 1; j < w; j++) o[j] = k[pm[j]]; }
    for (int z = 0; z < nA; z++) { R* o = Pm + (p0 + 2 * z + 1) * w8; for (int j = p0 + 2 * z + 2; j < p0 + 2 * nA; j += 2) o[j] = -Kr[pm[j] * w + z]; o[w - 2] = -Kr[pm[w - 2] * w + z]; }
    for (int i = 0; i < w; i += 2) Pm[i * w8 + i + 1] += i >= p0 && i < p0 + 2 * nA ? 1 : -1;
    double pf = 1; bool ok = true; for (int k = 0; k < w; k += 2) { const R *x = Pm + k * w8, *y = x + w8; const R v = x[k + 1]; if (!(fabs(v) > .05)) { ok = false; break; } pf *= v; const R iv = 1 / v;
      for (int i = k + 2; i < w; i++) { const R f = y[i] * iv, g = x[i] * iv; R* o = Pm + i * w8;
        #pragma omp simd
        for (int j = i / 16 * 16; j < w8; j++) o[j] += f * x[j] - g * y[j]; } }
    if (!ok) { for (int i = 0; i < w; i++) { K[i * w + i] = 0; for (int j = i + 1; j < w; j++) { double v = el(i, j) - (j == i + n); K[i * w + j] = v; K[j * w + i] = -v; } } pf = pfaff(K, w, nullptr, nullptr) * ((n * (n - 1) / 2) % 2 ? -1 : 1); slow++; }
    ratio = (n + (ok ? nA : 0)) % 2 ? -pf : pf; return ratio * exp(dj); }
  std::vector<R> BB, BE;
  void cache2() { cache(); BB.assign((size_t)C * C, 0); BE = BB;           // B0^T (minus Omega) B0 and B0^T (minus Omega) E
    std::vector<R> bt((size_t)C * C, 0), et = bt;
    for (int c = 0; c < C; c++) { int t = c / L; for (auto& e : m->rB[c - t * L]) { int k = idx[t * L + e.first]; if (k < 0) continue; const R f = (R)(m->sB[e.first * KB + e.second] * m->b[e.second]); R *p = &bt[(size_t)c * C]; p[k] += f; } }
    gemm(0, 1, C, C, N, (R)1, bt.data(), C, BU.data(), D, (R)0, BB.data(), C); gemm(0, 1, C, C, N, (R)1, bt.data(), C, EY.data(), D, (R)0, BE.data(), C); }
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
        for (auto& e : r5[j]) { int k = idx[t * L + e.first]; if (k < 0 || isR(k)) continue; double x = m->sB[e.first * KB + e.second] * m->kap[(e.second * 2 + (s2(e.first) == 3)) * 4 + xj]; if (x != 0) axpy(o, -x, &Om[(size_t)k * D]); }
        for (int q = 0; q < nR; q++) if (Rn[q] / L == t) { int d = slot[(size_t)(at[Rk[q]] % L) * L + j], i = Rn[q] % L, d2 = slot[(size_t)i * L + j]; double x = (d >= 0 ? m->sB[(size_t)(at[Rk[q]] % L) * KB + d] * m->b[d] : 0.0) - (d2 >= 0 ? bel(i, d2, s2(i) == 3, xj) : 0.0); if (x != 0) axpy(o, x, &Om[(size_t)Rk[q] * D]); }
        direct(n + y); }
      for (int y = 0; y < nC; y++) { direct(nA + y); memcpy(&ob[(size_t)(n + nA + y) * D], &EY[(size_t)(y / 2 * L + (y % 2 ? b : a)) * D], sizeof(R) * D); }
      for (int q = 0; q < nR; q++) { direct(nA + nC + q); if (!mv[q]) { direct(n + nA + nC + q); continue; } R* o = &ob[(size_t)(n + nA + nC + q) * D]; memset(o, 0, sizeof(R) * D); int t = Rn[q] / L, i = Rn[q] - t * L, pr = s2(i) == 3; for (int d = 0; d < KB; d++) { int j = m->nbB[i * KB + d]; double x = bel(i, d, pr, st(s2(j), t)); if (x != 0) axpy(o, x, &EY[(size_t)(t * L + j) * D]); } }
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
      int t = c / L; for (auto& e : m->rB[c - t * L]) { int k = idx[t * L + e.first]; if (k >= 0) axpy(&BU[(size_t)c * D], -m->sB[e.first * KB + e.second] * m->b[e.second], &Om[(size_t)k * D]); } } }
  double eloc() { cache(); ca = true; rr = 0; double e = 0; for (int i = 0; i < L; i++) if (s[i] == 3) e += m->U; for (int i = 0; i < L; i++) for (int d = 0; d < 4; d++) { int j = m->nn[4 * i + d]; for (int bit = 1; bit <= 2; bit++) if ((s[i] & bit) && !(s[j] & bit)) { double v = m->sn[4 * i + d] * prepare(i, j, s[i] ^ bit, s[j] ^ bit); e -= v; rr += v * v; } }
    if (m->t2 != 0) for (int i = 0; i < L; i++) for (int d = 0; d < 4; d++) { int j = m->dg[4 * i + d]; for (int bit = 1; bit <= 2; bit++) if ((s[i] & bit) && !(s[j] & bit)) { double v = m->t2 * m->sd[4 * i + d] * prepare(i, j, s[i] ^ bit, s[j] ^ bit); e -= v; rr += v * v; } }
    ca = false; return e; }
  double logpsi() const { return lpf + lj; }
};
