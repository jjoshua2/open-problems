#pragma once
#include "geom.hpp"
// psi = exp(U) det_up det_dn (1 + P).  Lengths in rs, g = G/|G|, k: wave vectors of the cell; like and unlike spins have their own numbers.
//   orbital k of electron i: exp(i k.X_i - k.Z_i.k),  X_i = r_i + sum_j sum_G (2/N) y_s g sin G.r_ij      backflow
//                                                     Z_i =       sum_j sum_G (2/N) s_s g g cos G.r_ij    second order in k: electron i moves with its hole
//   P = sum_{i<j} tau_ab(r_ij) d_a^i d_b^j, tau_ab = sum_G (2/N) t_s g_a g_b cos G.r_ij                    correlated motion of two electrons
//     + sum over classes L_c/N sum_{(k,l)->(K,L) in c} R_up(K<-k) R_dn(L<-l)                               lifts over the Fermi surface
//     + sum over spins and classes M_c/N sum_{pairs {k,l}->{K,L} in c} R(K<-k) R(L<-l) - R(L<-k) R(K<-l)   lifts of two like spins
//   (derivatives and lifts act on the determinants, R(K<-k): ratio of the determinants with orbital k replaced by the empty K)
//   Motion of three electrons, f: type and star, V_i^f = sum_j sum_G (2/N) g sin G.r_ij, A_i^f the same with cos and without g, H_ij^f = sum_G (2/N) g g cos G.r_ij:
//     X_i += sum_ff' r_ff' sum_j H_ij^f (V_i^f' - V_j^f')      electron i follows neighbours that are themselves displaced (second round of the backflow)
//          + sum_ff' d_ff' V_i^f A_i^f'                         displacement in a denser or thinner neighbourhood
//     Z_i += sum_ff' z_ff' V_i^f V_i^f'
//   U: contact term, waves u_s, three-electron terms U3 = sum_i v_ff' V_i^f.V_i^f' + a_ff' A_i^f A_i^f'
//   U3 grows with the cube of the number of electrons in a crowd, faster than their repulsion in U. With a cap c it enters as c N tanh(U3 / (c N)); U3 / N is about .01 in normal positions
struct Out {
  D ln, el, lap, P;
  int sign;
  V grad, O, gD;
};
static const int S6[3][3] = {{0, 1, 2}, {1, 3, 4}, {2, 4, 5}};
inline int S10(int a, int b, int c) {
  int x = (a == 0) + (b == 0) + (c == 0), y = (a == 1) + (b == 1) + (c == 1);
  static const int T[4][4] = {{9, 8, 7, 6}, {5, 4, 3, -1}, {2, 1, -1, -1}, {0, -1, -1, -1}};
  return T[x][y];
}
static const int I6[6][2] = {{0, 0}, {0, 1}, {0, 2}, {1, 1}, {1, 2}, {2, 2}};
struct WF {
  const Gas& g;
  int N, N3, ng, h[2], hE, oU, oY, oS, oT, o3, o0, oC, or3, od3, oz3;
  V u1, u2, cg, sg;
  std::vector<std::array<int, 3>> pairs;
  int np2;
  V kx[2], kk6[2], kE, kE6;
  std::vector<int> kidx[2], ksgn[2];  // occupied (half set) and empty wave vectors and their products k_a k_b (off-diagonal ones doubled)
  const D* p = nullptr;
  V X, Zt;  // moved coordinates, tensors Z (6 per electron)
  V A[2], Ph[2], Pm[2], Qm[2], G[2], gg;
  V Er, Ei;                                    // inverses; site matrices; empty orbitals of all electrons
  V Rr[2], Ri[2], Vr[2], Vi[2], Ar[2], Ai[2];  // ratios R(K<-k), their partners sum C R, inverse in the plane-wave basis
  V a[2], b[2], F3, A3, cl, sl;
  D P = 0, PL = 0, lg = 0, eps = 0.01, U3 = 0;
  long fixed = 0;
  int sp(int i) const { return i < g.n[0] ? 0 : 1; }
  WF(const Gas& g_) : g(g_), N(g_.N), N3(3 * g_.N), ng(g_.Gx.size()) {
    oU = g.off("U");
    oY = g.off("Y");
    oS = g.off("S");
    oT = g.off("T");
    o3 = g.off("3v");
    o0 = g.off("3a");
    oC = g.s3 ? g.off("3c") : -1;
    or3 = g.off("3r");
    od3 = g.off("3d");
    oz3 = g.off("3z");
    u1.resize(3 * ng);
    u2.resize(6 * ng);
    for (int k = 0; k < ng; k++) {
      D m = std::sqrt(g.Gx[k] * g.Gx[k] + g.Gy[k] * g.Gy[k] + g.Gz[k] * g.Gz[k]);
      u1[k] = g.Gx[k] / m;
      u1[ng + k] = g.Gy[k] / m;
      u1[2 * ng + k] = g.Gz[k] / m;
      for (int c = 0; c < 6; c++) u2[c * ng + k] = u1[I6[c][0] * ng + k] * u1[I6[c][1] * ng + k];
    }
    for (int i = 0; i < N; i++)
      for (int j = i + 1; j < N; j++) pairs.push_back({i, j, sp(i) == sp(j) ? 0 : 1});
    np2 = pairs.size();
    cg.resize(N * ng);
    sg.resize(N * ng);
    cl.resize(N * 2 * ng);
    sl.resize(N * 2 * ng);
    D bb = 2 * PI / g.L;
    auto six = [&](const D* k, D* o) {
      for (int c = 0; c < 6; c++) o[c] = k[I6[c][0]] * k[I6[c][1]] * (I6[c][0] == I6[c][1] ? 1 : 2);
    };
    for (int t = 0; t < 2; t++) {
      h[t] = g.okx[t].size();
      kx[t].resize(3 * h[t]);
      kk6[t].resize(6 * h[t]);
      for (int m = 0; m < h[t]; m++) {
        D k[3] = {bb * g.okx[t][m], bb * g.oky[t][m], bb * g.okz[t][m]};
        for (int c = 0; c < 3; c++) kx[t][3 * m + c] = k[c];
        six(k, &kk6[t][6 * m]);
      }
      if (!g.lifts.empty())
        for (auto& k : g.occ) {
          int m = -1, s = 0;
          for (int j = 0; j < h[t]; j++) {
            if (g.okx[t][j] == k[0] && g.oky[t][j] == k[1] && g.okz[t][j] == k[2]) {
              m = j;
              s = 1;
            }
            if (g.okx[t][j] == -k[0] && g.oky[t][j] == -k[1] && g.okz[t][j] == -k[2]) {
              m = j;
              s = -1;
            }
          }
          kidx[t].push_back(m);
          ksgn[t].push_back(s);
        }
    }
    hE = g.lifts.empty() ? 0 : g.emp.size();
    kE.resize(3 * hE);
    kE6.resize(6 * hE);
    for (int m = 0; m < hE; m++) {
      D k[3] = {bb * g.emp[m][0], bb * g.emp[m][1], bb * g.emp[m][2]};
      for (int c = 0; c < 3; c++) kE[3 * m + c] = k[c];
      six(k, &kE6[6 * m]);
    }
    X.resize(N3);
    Zt.resize(6 * N);
    gg.resize(N3);
  }
  void setp(const D* q) { p = q; }
  bool move3() const {  // any number for the motion of three electrons?
    if (!g.s3) return false;
    for (int k = or3; k < oz3 + g.nf * (g.nf + 1) / 2; k++)
      if (p[k] != 0) return true;
    return false;
  }
  V W3, D3, Q3;  // sum_f' r_ff' V_i^f', sum_f' d_ff' A_i^f', sum_f' z_ff' V_i^f' (symmetric)
  void motion3() {
    const int nf = g.nf, S = g.s3;
    const D iN = 1.0 / N;
    W3.assign((size_t)N * nf * 3, 0.0);
    Q3 = W3;
    D3.assign((size_t)N * nf, 0.0);
    for (int i = 0; i < N; i++) {
      int m = 0;
      for (int f = 0; f < nf; f++)
        for (int q = f; q < nf; q++, m++) {
          D z = .5 * p[oz3 + m];
          for (int c = 0; c < 3; c++) {
            Q3[(i * nf + f) * 3 + c] += z * F3[(i * nf + q) * 3 + c];
            Q3[(i * nf + q) * 3 + c] += z * F3[(i * nf + f) * 3 + c];
          }
        }
      for (int f = 0; f < nf; f++)
        for (int q = 0; q < nf; q++) {
          D3[i * nf + f] += p[od3 + f * nf + q] * A3[i * nf + q];
          for (int c = 0; c < 3; c++) W3[(i * nf + f) * 3 + c] += p[or3 + f * nf + q] * F3[(i * nf + q) * 3 + c];
        }
      for (int f = 0; f < nf; f++) {
        const D *v = &F3[(i * nf + f) * 3], *q = &Q3[(i * nf + f) * 3];
        for (int c = 0; c < 3; c++) X[3 * i + c] += D3[i * nf + f] * v[c];
        for (int c = 0; c < 6; c++) Zt[6 * i + c] += .5 * (v[I6[c][0]] * q[I6[c][1]] + v[I6[c][1]] * q[I6[c][0]]);
      }
    }
    const int M = g.first[S];
    V C(M), Z(M);
    for (int ty = 0; ty < 2; ty++)
      for (int t = 0; t < 2; t++) {  // sources j of spin t, moved electrons i of spin t (like) or 1 - t (unlike)
        std::fill(C.begin(), C.end(), 0.0);
        std::fill(Z.begin(), Z.end(), 0.0);
        for (int j = g.o[t]; j < g.o[t] + g.n[t]; j++)
          for (int s = 0; s < S; s++) {
            const D* w = &W3[(j * nf + ty * S + s) * 3];
            for (int k = g.first[s]; k < g.first[s + 1]; k++) {
              D x = w[0] * u1[k] + w[1] * u1[ng + k] + w[2] * u1[2 * ng + k];
              C[k] += x * cg[j * ng + k];
              Z[k] += x * sg[j * ng + k];
            }
          }
        int u = ty ? 1 - t : t;
        for (int i = g.o[u]; i < g.o[u] + g.n[u]; i++)
          for (int s = 0; s < S; s++) {
            const D* w = &W3[(i * nf + ty * S + s) * 3];
            for (int k = g.first[s]; k < g.first[s + 1]; k++) {
              D x = w[0] * u1[k] + w[1] * u1[ng + k] + w[2] * u1[2 * ng + k], c = cg[i * ng + k], z = sg[i * ng + k];
              D y = 2 * iN * (x * (c * a[t][k] + z * b[t][k]) - c * C[k] - z * Z[k]);
              for (int e = 0; e < 3; e++) X[3 * i + e] += y * u1[e * ng + k];
            }
          }
      }
  }
  D cap() const { return oC < 0 ? 0 : N * p[oC]; }  // of the whole cell; 0: none
  void phases(const D* r) {
    int M = g.gmax;
    static thread_local V c, s;
    c.resize(3 * (M + 1));
    s.resize(3 * (M + 1));
    for (int i = 0; i < N; i++) {
      for (int a_ = 0; a_ < 3; a_++) {
        D t = 2 * PI / g.L * r[3 * i + a_], c1 = std::cos(t), s1 = std::sin(t);
        D *cc = &c[a_ * (M + 1)], *ss = &s[a_ * (M + 1)];
        cc[0] = 1;
        ss[0] = 0;
        for (int m = 1; m <= M; m++) {
          cc[m] = cc[m - 1] * c1 - ss[m - 1] * s1;
          ss[m] = ss[m - 1] * c1 + cc[m - 1] * s1;
        }
      }
      for (int k = 0; k < ng; k++) {
        int x = g.gx[k], y = g.gy[k], z = g.gz[k];
        int ax = abs(x), ay = abs(y), az = abs(z);
        D ca = c[ax], sa = x < 0 ? -s[ax] : s[ax], cb = c[M + 1 + ay], sb = y < 0 ? -s[M + 1 + ay] : s[M + 1 + ay], cc = c[2 * (M + 1) + az],
          sc = z < 0 ? -s[2 * (M + 1) + az] : s[2 * (M + 1) + az];
        D u = ca * cb - sa * sb, v = sa * cb + ca * sb;
        cg[i * ng + k] = u * cc - v * sc;
        sg[i * ng + k] = v * cc + u * sc;
      }
    }
  }
  static D inv(int n, V& M, V& A, int& sg_) {
    A.assign(n * n, 0);
    for (int i = 0; i < n; i++) A[i * n + i] = 1;
    D l = 0;
    for (int c = 0; c < n; c++) {
      int q = c;
      for (int i = c + 1; i < n; i++)
        if (std::fabs(M[i * n + c]) > std::fabs(M[q * n + c])) q = i;
      if (q != c) {
        for (int k = 0; k < n; k++) {
          std::swap(M[q * n + k], M[c * n + k]);
          std::swap(A[q * n + k], A[c * n + k]);
        }
        sg_ = -sg_;
      }
      D d = M[c * n + c];
      if (d < 0) sg_ = -sg_;
      l += std::log(std::fabs(d));
      d = 1 / d;
      for (int k = 0; k < n; k++) {
        M[c * n + k] *= d;
        A[c * n + k] *= d;
      }
      for (int i = 0; i < n; i++)
        if (i != c) {
          D f = M[i * n + c];
          if (f != 0)
            for (int k = 0; k < n; k++) {
              M[i * n + k] -= f * M[c * n + k];
              A[i * n + k] -= f * A[c * n + k];
            }
        }
    }
    return l;
  }
  void contact(D r, int ty, D& f, D& f1, D& f2) const {
    D F = g.F[ty], c = g.rs * (ty ? 0.5 : 0.25);
    if (r >= g.Lc) {
      f = f1 = f2 = 0;
      return;
    }
    D x = r / g.Lc, w = 1 - x * x, q = w * w * w, q1 = -6 * x * w * w / g.Lc, q2 = (-6 * w * w + 24 * x * x * w) / g.Lc / g.Lc;
    D e = -c * F * std::exp(-r / F), e1 = -e / F, e2 = e / F / F;
    f = e * q;
    f1 = e1 * q + e * q1;
    f2 = e2 * q + 2 * e1 * q1 + e * q2;
  }
  D dets(int& sign) {
    D U = 0;
    for (int t = 0; t < 2; t++) {
      int n = g.n[t], o = g.o[t], H = h[t];
      if (!n) continue;
      V& F = Ph[t];
      F.resize(n * n);
      static thread_local V M;
      for (int i = 0; i < n; i++) {
        F[i * n] = 1;
        const D *x = &X[3 * (o + i)], *z = &Zt[6 * (o + i)];
        for (int m = 0; m < H; m++) {
          const D *k = &kx[t][3 * m], *q = &kk6[t][6 * m];
          D al = k[0] * x[0] + k[1] * x[1] + k[2] * x[2], be = 0;
          for (int c = 0; c < 6; c++) be += q[c] * z[c];
          D e = std::exp(-be);
          F[i * n + 1 + m] = e * std::cos(al);
          F[i * n + 1 + H + m] = e * std::sin(al);
        }
      }
      M = F;
      U += inv(n, M, A[t], sign);
      Pm[t].resize(H * n * n);
      Qm[t].resize(H * n * n);
      G[t].assign(3 * n * n, 0.0);
      for (int m = 0; m < H; m++)
        for (int i = 0; i < n; i++) {
          D c = F[i * n + 1 + m], s = F[i * n + 1 + H + m];
          const D *ac = &A[t][(1 + m) * n], *as = &A[t][(1 + H + m) * n];
          D *x = &Pm[t][(m * n + i) * n], *y = &Qm[t][(m * n + i) * n];
          for (int j = 0; j < n; j++) {
            x[j] = -s * ac[j] + c * as[j];
            y[j] = -c * ac[j] - s * as[j];
          }
          for (int a_ = 0; a_ < 3; a_++) {
            D k = kx[t][3 * m + a_];
            if (k != 0) {
              D* z = &G[t][(a_ * n + i) * n];
              for (int j = 0; j < n; j++) z[j] += k * x[j];
            }
          }
        }
      for (int i = 0; i < n; i++)
        for (int a_ = 0; a_ < 3; a_++) gg[3 * (o + i) + a_] = G[t][(a_ * n + i) * n + i];
    }
    return U;
  }
  void ratios() {  // P of the lifts, the ratios and their partners
    PL = 0;
    if (!hE) return;
    Er.resize(N * hE);
    Ei.resize(N * hE);
    for (int i = 0; i < N; i++) {
      const D *x = &X[3 * i], *z = &Zt[6 * i];
      for (int m = 0; m < hE; m++) {
        const D *k = &kE[3 * m], *q = &kE6[6 * m];
        D al = k[0] * x[0] + k[1] * x[1] + k[2] * x[2], be = 0;
        for (int c = 0; c < 6; c++) be += q[c] * z[c];
        D e = std::exp(-be);
        Er[i * hE + m] = e * std::cos(al);
        Ei[i * hE + m] = e * std::sin(al);
      }
    }
    for (int t = 0; t < 2; t++) {
      int n = g.n[t], o = g.o[t], H = h[t];
      Ar[t].resize(n * n);
      Ai[t].resize(n * n);
      for (int k = 0; k < n; k++) {
        int m = kidx[t][k], s = ksgn[t][k];
        for (int j = 0; j < n; j++) {
          Ar[t][k * n + j] = m < 0 ? A[t][j] : .5 * A[t][(1 + m) * n + j];
          Ai[t][k * n + j] = m < 0 ? 0 : -.5 * s * A[t][(1 + H + m) * n + j];
        }
      }
      Rr[t].assign(hE * n, 0.0);
      Ri[t].assign(hE * n, 0.0);
      Vr[t].assign(hE * n, 0.0);
      Vi[t].assign(hE * n, 0.0);
      for (int k = 0; k < n; k++)
        for (int j = 0; j < n; j++) {
          D x = Ar[t][k * n + j], y = Ai[t][k * n + j];
          const D *e = &Er[(o + j) * hE], *f = &Ei[(o + j) * hE];
          D *u = &Rr[t][k * hE], *v = &Ri[t][k * hE];
#pragma omp simd
          for (int m = 0; m < hE; m++) {
            u[m] += x * e[m] - y * f[m];
            v[m] += x * f[m] + y * e[m];
          }
        }
    }
    // -k is the partner of k: R(-L<-l) = conj R(L<- -l). Entries with K in the positive half count twice.
    for (auto& f : g.lifts) {
      D c = 2 * f.w * p[f.c] / N;
      if (c == 0) continue;
      int l = f.cL ? neg(f.l) : f.l, x = f.k * hE + f.K, y = l * hE + f.L;
      D s = f.cL ? -1 : 1, ur = Rr[f.t1][x], ui = Ri[f.t1][x], vr = Rr[f.t2][y], vi = Ri[f.t2][y];
      Vr[f.t1][x] += c * vr;
      Vi[f.t1][x] += c * s * vi;
      Vr[f.t2][y] += c * ur;
      Vi[f.t2][y] += c * s * ui;
      PL += c * (ur * vr - s * ui * vi);
    }
  }
  std::vector<int> negk;
  int neg(int k) {
    if (negk.empty()) {
      negk.resize(g.occ.size());
      for (size_t i = 0; i < g.occ.size(); i++)
        for (size_t j = 0; j < g.occ.size(); j++)
          if (g.occ[j][0] == -g.occ[i][0] && g.occ[j][1] == -g.occ[i][1] && g.occ[j][2] == -g.occ[i][2]) negk[i] = j;
    }
    return negk[k];
  }
  D value(const D* r, int& sign) {
    phases(r);
    const D iN = 1.0 / N;
    D U = 0;
    for (int t = 0; t < 2; t++) {
      a[t].assign(ng, 0);
      b[t].assign(ng, 0);
    }
    for (int i = 0; i < N; i++) {
      int t = sp(i);
      for (int k = 0; k < ng; k++) {
        a[t][k] += cg[i * ng + k];
        b[t][k] += sg[i * ng + k];
      }
    }
    for (auto& q : pairs) {
      D d[3], r2 = 0;
      for (int c = 0; c < 3; c++) d[c] = r[3 * q[0] + c] - r[3 * q[1] + c];
      g.mic(d);
      for (int c = 0; c < 3; c++) r2 += d[c] * d[c];
      D f, f1, f2;
      contact(std::sqrt(r2), q[2], f, f1, f2);
      U += f;
    }
    int nf = g.nf;
    F3.assign(N * nf * 3, 0.0);
    A3.assign(N * nf, 0.0);
    for (int i = 0; i < N; i++) {
      int t = sp(i);
      const D *c = &cg[i * ng], *q = &sg[i * ng], *a0 = &a[t][0], *b0 = &b[t][0], *a1 = &a[1 - t][0], *b1 = &b[1 - t][0];
      D *cl = &this->cl[i * 2 * ng], *sl = &this->sl[i * 2 * ng];
#pragma omp simd
      for (int k = 0; k < ng; k++) {
        D x = a0[k] - c[k], y = b0[k] - q[k];
        cl[k] = c[k] * x + q[k] * y;
        sl[k] = q[k] * x - c[k] * y;
        cl[ng + k] = c[k] * a1[k] + q[k] * b1[k];
        sl[ng + k] = q[k] * a1[k] - c[k] * b1[k];
      }
      for (int s = 0; s < g.sJ; s++) {
        D x = 0, y = 0;
        for (int k = g.first[s]; k < g.first[s + 1]; k++) {
          x += cl[k];
          y += cl[ng + k];
        }
        U += iN * (p[oU + s] * x + p[oU + g.sJ + s] * y);
      }
      D x3[3] = {0, 0, 0}, z6[6] = {0, 0, 0, 0, 0, 0};
      for (int ty = 0; ty < 2; ty++) {
        const D *C = cl + ty * ng, *Z = sl + ty * ng;
        for (int s = 0; s < g.sB; s++) {
          D y = 2 * iN * p[oY + ty * g.sB + s];
          if (y == 0 && s >= g.s3) continue;
          D v[3] = {0, 0, 0};
          for (int k = g.first[s]; k < g.first[s + 1]; k++) {
            v[0] += Z[k] * u1[k];
            v[1] += Z[k] * u1[ng + k];
            v[2] += Z[k] * u1[2 * ng + k];
          }
          for (int c = 0; c < 3; c++) x3[c] += y * v[c];
          if (s < g.s3)
            for (int c = 0; c < 3; c++) F3[(i * nf + ty * g.s3 + s) * 3 + c] = 2 * iN * v[c];
        }
        for (int s = 0; s < g.s3; s++) {
          D z = 0;
          for (int k = g.first[s]; k < g.first[s + 1]; k++) z += C[k];
          A3[i * nf + ty * g.s3 + s] = 2 * iN * z;
        }
        for (int s = 0; s < g.sS; s++) {
          D y = 2 * iN * p[oS + ty * g.sS + s];
          if (y == 0) continue;
          for (int c = 0; c < 6; c++) {
            D z = 0;
            const D* w = &u2[c * ng];
            for (int k = g.first[s]; k < g.first[s + 1]; k++) z += C[k] * w[k];
            z6[c] += y * z;
          }
        }
      }
      for (int c = 0; c < 3; c++) X[3 * i + c] = r[3 * i + c] + x3[c];
      for (int c = 0; c < 6; c++) Zt[6 * i + c] = z6[c];
    }
    if (move3()) motion3();
    U3 = 0;
    int z = 0;
    for (int s = 0; s < nf; s++)
      for (int q = s; q < nf; q++, z++) {
        if (p[o3 + z] == 0 && p[o0 + z] == 0) continue;
        D v = 0, w = 0;
        for (int i = 0; i < N; i++) {
          v += A3[i * nf + s] * A3[i * nf + q];
          for (int d = 0; d < 3; d++) w += F3[(i * nf + s) * 3 + d] * F3[(i * nf + q) * 3 + d];
        }
        U3 += p[o3 + z] * w + p[o0 + z] * v;
      }
    D top = cap();
    U += top > 0 ? top * std::tanh(U3 / top) : U3;
    sign = 1;
    U += dets(sign);
    P = 0;
    for (int s = 0; s < g.sT; s++) {
      D tl = p[oT + s] * iN, tu = p[oT + g.sT + s] * iN;
      if (tl == 0 && tu == 0) continue;
      for (int k = g.first[s]; k < g.first[s + 1]; k++) {
        D fr[2] = {0, 0}, fi[2] = {0, 0}, dg[2] = {0, 0};
        for (int i = 0; i < N; i++) {
          int t = sp(i);
          D x = u1[k] * gg[3 * i] + u1[ng + k] * gg[3 * i + 1] + u1[2 * ng + k] * gg[3 * i + 2];
          fr[t] += x * cg[i * ng + k];
          fi[t] += x * sg[i * ng + k];
          dg[t] += x * x;
        }
        P += 2 * tu * (fr[0] * fr[1] + fi[0] * fi[1]) + tl * (fr[0] * fr[0] + fi[0] * fi[0] - dg[0] + fr[1] * fr[1] + fi[1] * fi[1] - dg[1]);
        if (tl != 0)
          for (int t = 0; t < 2; t++) {
            int n = g.n[t], o = g.o[t];
            D x = 0;
            static thread_local V pr;
            pr.resize(n * n);
            if (!n) continue;
            const D* g0 = &G[t][0];
            for (int i = 0; i < n * n; i++) pr[i] = u1[k] * g0[i] + u1[ng + k] * g0[n * n + i] + u1[2 * ng + k] * g0[2 * n * n + i];
            for (int i = 0; i < n; i++)
              for (int j = 0; j < i; j++)
                x += 2 * pr[i * n + j] * pr[j * n + i] * (cg[(o + i) * ng + k] * cg[(o + j) * ng + k] + sg[(o + i) * ng + k] * sg[(o + j) * ng + k]);
            P -= tl * x;
          }
      }
    }
    ratios();
    P += PL;
    D q = 1 + P, w = 0;
    for (D x : gg) w += x * x;
    lg = .5 * std::log(1 + eps * w / q / q);
    if (q < 0) sign = -sign;
    return U + std::log(std::fabs(q));
  }
  void add_(D* to, D x, const D* u) const {
    const int M = N3;
#pragma omp simd
    for (int e = 0; e < M; e++) to[e] += x * u[e];
  }
  void raw(const D* r, Out& o, bool wantO, bool wantL);
  void full(const D* r, Out& o, bool wantO, bool wantL);
};
