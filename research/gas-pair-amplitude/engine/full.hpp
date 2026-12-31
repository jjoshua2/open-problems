#pragma once
#include "wave.hpp"
#include "kernel.hpp"
// ln|psi| with its gradient, its Laplacian (hence the local energy) and its derivatives with respect to the parameters, all in closed form
void WF::raw(const D* r, Out& O, bool wantO, bool wantL) {
  D ln = value(r, O.sign);
  O.ln = ln;
  O.P = P;
  const D iN = 1.0 / N, q = 1 + P;
  const int nf = g.nf, S = g.s3, H2 = hE;
  V& gr = O.grad;
  gr.assign(N3, 0.0);
  D lap = 0;
  O.O.assign(wantO ? g.np : 0, 0.0);
  V kk(g.nst);
  for (int s = 0; s < g.nst; s++) kk[s] = std::sqrt(g.G2[s]);
  const D* GX[3] = {&g.Gx[0], &g.Gy[0], &g.Gz[0]};
  // ---- pair functions
  for (auto& pr : pairs) {
    int i = pr[0], j = pr[1];
    D d[3], r2 = 0;
    for (int c = 0; c < 3; c++) d[c] = r[3 * i + c] - r[3 * j + c];
    g.mic(d);
    for (int c = 0; c < 3; c++) r2 += d[c] * d[c];
    D x = std::sqrt(r2), f, f1, f2;
    contact(x, pr[2], f, f1, f2);
    lap += 2 * (f2 + 2 * f1 / x);
    for (int c = 0; c < 3; c++) {
      gr[3 * i + c] += f1 / x * d[c];
      gr[3 * j + c] -= f1 / x * d[c];
    }
  }
  for (int i = 0; i < N; i++)
    for (int ty = 0; ty < 2; ty++) {
      const D *C = &cl[(i * 2 + ty) * ng], *Z = &sl[(i * 2 + ty) * ng];
      for (int s = 0; s < g.sJ; s++) {
        D u = 2 * iN * p[oU + ty * g.sJ + s], c = 0, x = 0, y = 0, z = 0;
        for (int k = g.first[s]; k < g.first[s + 1]; k++) {
          c += C[k];
          x += Z[k] * GX[0][k];
          y += Z[k] * GX[1][k];
          z += Z[k] * GX[2][k];
        }
        lap -= u * g.G2[s] * c;
        gr[3 * i] -= u * x;
        gr[3 * i + 1] -= u * y;
        gr[3 * i + 2] -= u * z;
        if (wantO) O.O[oU + ty * g.sJ + s] += iN * c;
      }
    }
  // ---- tensors of every pair, one per star: H_ab = (2/N) sum g_a g_b cos, v_a with sin, T_abc with sin
  const int sQ = std::max(g.sS, g.sT), sH = std::max(std::max(S, sQ), g.sB);
  static thread_local V co, si, HH, VV, tau, dt, lt, AA, dX, dZ, LX, LZ;
  co.resize(ng);
  si.resize(ng);
  const int nm = g.first[sH];
  const bool m3 = move3();
  static thread_local V T3;
  if (m3) T3.assign((size_t)np2 * S * 10, 0.0);
  static thread_local V u3;
  if ((int)u3.size() != 10 * ng) { u3.resize(10 * ng); }
  for (int a_ = 0; a_ < 3; a_++)
    for (int b_ = a_; b_ < 3; b_++)
      for (int c = b_; c < 3; c++)
        for (int k = 0; k < g.first[std::max(sQ, S)]; k++) u3[S10(a_, b_, c) * ng + k] = u1[a_ * ng + k] * u1[b_ * ng + k] * u1[c * ng + k];
  HH.assign((size_t)np2 * sH * 6, 0.0);
  VV.assign((size_t)np2 * std::max(1, S) * 3, 0.0);
  tau.assign(np2 * 6, 0.0);
  dt.assign(np2 * 10, 0.0);
  lt.assign(np2 * 6, 0.0);
  dX.assign((size_t)N3 * N3, 0.0);
  dZ.assign((size_t)6 * N * N3, 0.0);
  LX.assign(N3, 0.0);
  LZ.assign(6 * N, 0.0);
  for (int e = 0; e < N3; e++) dX[(size_t)e * N3 + e] = 1;
  for (int z = 0; z < np2; z++) {
    int i = pairs[z][0], j = pairs[z][1], ty = pairs[z][2];
    const D *ci = &cg[i * ng], *s1 = &sg[i * ng], *cj = &cg[j * ng], *s2 = &sg[j * ng];
#pragma omp simd
    for (int k = 0; k < nm; k++) {
      co[k] = 2 * iN * (ci[k] * cj[k] + s1[k] * s2[k]);
      si[k] = 2 * iN * (s1[k] * cj[k] - ci[k] * s2[k]);
    }
    D hy[6] = {0, 0, 0, 0, 0, 0}, zs[10] = {0, 0, 0, 0, 0, 0, 0, 0, 0, 0};
    for (int s = 0; s < sH; s++) {
      D* H = &HH[((size_t)z * sH + s) * 6];
      int k0 = g.first[s], k1 = g.first[s + 1];
      for (int c = 0; c < 6; c++) {
        const D* w = &u2[c * ng];
        D x = 0;
#pragma omp simd reduction(+ : x)
        for (int k = k0; k < k1; k++) x += co[k] * w[k];
        H[c] = x;
      }
      if (s < S)
        for (int c = 0; c < 3; c++) {
          const D* w = &u1[c * ng];
          D x = 0;
          for (int k = k0; k < k1; k++) x += si[k] * w[k];
          VV[((size_t)z * S + s) * 3 + c] = x;
        }
      if (m3 && s < S)
        for (int m = 0; m < 10; m++) {
          const D* w = &u3[m * ng];
          D x = 0;
#pragma omp simd reduction(+ : x)
          for (int k = k0; k < k1; k++) x += si[k] * w[k];
          T3[((size_t)z * S + s) * 10 + m] = x;
        }
      if (s < g.sB) {
        D y = p[oY + ty * g.sB + s] * kk[s];
        for (int c = 0; c < 6; c++) hy[c] += y * H[c];
      }
      if (s < sQ) {
        D t = s < g.sT ? p[oT + ty * g.sT + s] : 0, w1 = t * kk[s], w2 = s < g.sS ? p[oS + ty * g.sS + s] * kk[s] : 0;
        for (int m = 0; m < 6; m++) {
          tau[z * 6 + m] += t * H[m];
          lt[z * 6 + m] -= 2 * g.G2[s] * t * H[m];
        }
        for (int m = 0; m < 10; m++) {
          const D* w = &u3[m * ng];
          D x = 0;
#pragma omp simd reduction(+ : x)
          for (int k = k0; k < k1; k++) x += si[k] * w[k];
          dt[z * 10 + m] -= w1 * x;
          zs[m] -= w2 * x;
        }
      }
    }
    for (int a_ = 0; a_ < 3; a_++)
      for (int c = 0; c < 3; c++) {
        D x = hy[S6[a_][c]];
        dX[(size_t)(3 * i + a_) * N3 + 3 * i + c] += x;
        dX[(size_t)(3 * i + a_) * N3 + 3 * j + c] = -x;
        dX[(size_t)(3 * j + a_) * N3 + 3 * j + c] += x;
        dX[(size_t)(3 * j + a_) * N3 + 3 * i + c] = -x;
      }
    if (g.sS)
      for (int m = 0; m < 6; m++)
        for (int c = 0; c < 3; c++) {
          D x = zs[S10(I6[m][0], I6[m][1], c)];
          dZ[(size_t)(6 * i + m) * N3 + 3 * i + c] += x;
          dZ[(size_t)(6 * i + m) * N3 + 3 * j + c] = -x;
          dZ[(size_t)(6 * j + m) * N3 + 3 * i + c] = x;
          dZ[(size_t)(6 * j + m) * N3 + 3 * j + c] -= x;
        }
  }
  for (int i = 0; i < N; i++)
    for (int ty = 0; ty < 2; ty++) {
      const D *C = &cl[(i * 2 + ty) * ng], *Z = &sl[(i * 2 + ty) * ng];
      for (int s = 0; s < g.sB; s++) {
        D y = -4 * iN * g.G2[s] * p[oY + ty * g.sB + s];
        if (y != 0)
          for (int c = 0; c < 3; c++) {
            D x = 0;
            const D* w = &u1[c * ng];
            for (int k = g.first[s]; k < g.first[s + 1]; k++) x += Z[k] * w[k];
            LX[3 * i + c] += y * x;
          }
      }
      for (int s = 0; s < g.sS; s++) {
        D y = -4 * iN * g.G2[s] * p[oS + ty * g.sS + s];
        if (y != 0)
          for (int c = 0; c < 6; c++) {
            D x = 0;
            const D* w = &u2[c * ng];
            for (int k = g.first[s]; k < g.first[s + 1]; k++) x += C[k] * w[k];
            LZ[6 * i + c] += y * x;
          }
      }
    }
  // ---- motion of three electrons: slopes and Laplacians of X and Z
  if (m3) {
    static thread_local V dV, dA, dW, dU, dQ;
    const size_t fe = (size_t)nf * N3;
    dV.assign(N * fe * 3, 0.0);  // [i][f][c][e]
    dA.assign(N * fe, 0.0);
    for (int z = 0; z < np2; z++) {
      int i = pairs[z][0], j = pairs[z][1], ty = pairs[z][2];
      for (int s = 0; s < S; s++) {
        const int f = ty * S + s;
        const D *H = &HH[((size_t)z * sH + s) * 6], *v = &VV[((size_t)z * S + s) * 3];
        D *x = &dV[(i * nf + f) * 3 * (size_t)N3], *y = &dV[(j * nf + f) * 3 * (size_t)N3], *u = &dA[(i * nf + f) * (size_t)N3], *w = &dA[(j * nf + f) * (size_t)N3];
        for (int c = 0; c < 3; c++) {
          for (int a_ = 0; a_ < 3; a_++) {
            D h = kk[s] * H[S6[a_][c]];
            x[a_ * N3 + 3 * i + c] += h;
            x[a_ * N3 + 3 * j + c] = -h;
            y[a_ * N3 + 3 * j + c] += h;
            y[a_ * N3 + 3 * i + c] = -h;
          }
          D h = kk[s] * v[c];
          u[3 * i + c] -= h;
          u[3 * j + c] = h;
          w[3 * j + c] += h;
          w[3 * i + c] = -h;
        }
      }
    }
    // the sums over f' with their slopes: W (r), U (d), Q (z, symmetric)
    V CC(nf * nf), cd(nf * nf), cz(nf * nf), g2(nf);
    int m = 0;
    for (int f = 0; f < nf; f++) {
      g2[f] = -2 * g.G2[f % S];
      for (int q = 0; q < nf; q++) {
        CC[f * nf + q] = p[or3 + f * nf + q];
        cd[f * nf + q] = p[od3 + f * nf + q];
      }
      for (int q = f; q < nf; q++, m++) {
        cz[f * nf + q] += .5 * p[oz3 + m];
        cz[q * nf + f] += .5 * p[oz3 + m];
      }
    }
    dW.assign(N * fe * 3, 0.0);
    dQ.assign(N * fe * 3, 0.0);
    dU.assign(N * fe, 0.0);
    V lW((size_t)N * nf * 3, 0.0), lQ = lW, lU((size_t)N * nf, 0.0);
    for (int i = 0; i < N; i++) {
      axpys(nf, nf, 3 * (size_t)N3, &CC[0], nf, &dV[i * fe * 3], 3 * N3, &dW[i * fe * 3], 3 * N3, 1);
      axpys(nf, nf, 3 * (size_t)N3, &cz[0], nf, &dV[i * fe * 3], 3 * N3, &dQ[i * fe * 3], 3 * N3, 1);
      axpys(nf, nf, N3, &cd[0], nf, &dA[i * fe], N3, &dU[i * fe], N3, 1);
      for (int f = 0; f < nf; f++)
        for (int q = 0; q < nf; q++) {
          lU[i * nf + f] += cd[f * nf + q] * g2[q] * A3[i * nf + q];
          for (int c = 0; c < 3; c++) {
            lW[(i * nf + f) * 3 + c] += CC[f * nf + q] * g2[q] * F3[(i * nf + q) * 3 + c];
            lQ[(i * nf + f) * 3 + c] += cz[f * nf + q] * g2[q] * F3[(i * nf + q) * 3 + c];
          }
        }
    }
    auto sum = [&](const D* x, const D* y) {
      D z = 0;
#pragma omp simd reduction(+ : z)
      for (int e = 0; e < N3; e++) z += x[e] * y[e];
      return z;
    };
    auto ad = [&](D* to, D x, const D* u) {
#pragma omp simd
      for (int e = 0; e < N3; e++) to[e] += x * u[e];
    };
    for (int i = 0; i < N; i++)
      for (int f = 0; f < nf; f++) {
        const D *v = &F3[(i * nf + f) * 3], *qv = &Q3[(i * nf + f) * 3], *lq = &lQ[(i * nf + f) * 3], *dv = &dV[(i * fe + f * (size_t)N3) * 3], *dq = &dQ[(i * fe + f * (size_t)N3) * 3];
        const D u = D3[i * nf + f], *du = &dU[i * fe + f * (size_t)N3];
        for (int c = 0; c < 3; c++) {
          D* to = &dX[(size_t)(3 * i + c) * N3];
          ad(to, u, dv + c * N3);
          ad(to, v[c], du);
          LX[3 * i + c] += g2[f] * v[c] * u + v[c] * lU[i * nf + f] + 2 * sum(dv + c * N3, du);
        }
        for (int m = 0; m < 6; m++) {
          int a_ = I6[m][0], b_ = I6[m][1];
          D* to = &dZ[(size_t)(6 * i + m) * N3];
          ad(to, qv[b_], dv + a_ * N3);
          ad(to, qv[a_], dv + b_ * N3);
          LZ[6 * i + m] += g2[f] * v[a_] * qv[b_] + v[a_] * lq[b_] + 2 * sum(dv + a_ * N3, dq + b_ * N3);
        }
      }
    // second round: M_ij = sum_s H_ij^s (W_i^s - W_j^s)
    static thread_local V dD, dM;
    dD.resize(3 * N3);
    dM.resize(3 * N3);
    for (int z = 0; z < np2; z++) {
      int i = pairs[z][0], j = pairs[z][1], ty = pairs[z][2];
      D lM[3] = {0, 0, 0};
      std::fill(dM.begin(), dM.end(), 0.0);
      for (int s = 0; s < S; s++) {
        const int f = ty * S + s;
        const D *H = &HH[((size_t)z * sH + s) * 6], *t3 = &T3[((size_t)z * S + s) * 10], *wi = &dW[(i * fe + f * (size_t)N3) * 3], *wj = &dW[(j * fe + f * (size_t)N3) * 3];
        D dd[3], ld[3];
        for (int c = 0; c < 3; c++) {
          dd[c] = W3[(i * nf + f) * 3 + c] - W3[(j * nf + f) * 3 + c];
          ld[c] = lW[(i * nf + f) * 3 + c] - lW[(j * nf + f) * 3 + c];
        }
#pragma omp simd
        for (int e = 0; e < 3 * N3; e++) dD[e] = wi[e] - wj[e];
        for (int a_ = 0; a_ < 3; a_++)
          for (int b_ = 0; b_ < 3; b_++) {
            D h = H[S6[a_][b_]];
            ad(&dM[a_ * N3], h, &dD[b_ * N3]);
            lM[a_] += h * (-2 * g.G2[s] * dd[b_] + ld[b_]);
            for (int c = 0; c < 3; c++) {
              D t = -kk[s] * t3[S10(a_, b_, c)];
              dM[a_ * N3 + 3 * i + c] += t * dd[b_];
              dM[a_ * N3 + 3 * j + c] -= t * dd[b_];
              lM[a_] += 2 * t * (dD[b_ * N3 + 3 * i + c] - dD[b_ * N3 + 3 * j + c]);
            }
          }
      }
      for (int a_ = 0; a_ < 3; a_++) {
        ad(&dX[(size_t)(3 * i + a_) * N3], 1, &dM[a_ * N3]);
        ad(&dX[(size_t)(3 * j + a_) * N3], -1, &dM[a_ * N3]);
        LX[3 * i + a_] += lM[a_];
        LX[3 * j + a_] -= lM[a_];
      }
    }
  }
  // ---- three-electron terms
  if (S) {
    const D top = cap(), th = top > 0 ? std::tanh(U3 / top) : 0, dth = 1 - th * th;  // slope of the cap
    V g3(N3, 0.0);
    D l3 = 0, sq = 0;
    V C1(nf * nf), C0(nf * nf);
    int m = 0;
    for (int s = 0; s < nf; s++)
      for (int u = s; u < nf; u++, m++) {
        D x = p[o3 + m], y = p[o0 + m];
        C1[s * nf + u] = C1[u * nf + s] = s == u ? 2 * x : x;
        C0[s * nf + u] = C0[u * nf + s] = s == u ? 2 * y : y;
        if (wantO) {
          D v = 0, w = 0;
          for (int i = 0; i < N; i++) {
            v += A3[i * nf + s] * A3[i * nf + u];
            for (int c = 0; c < 3; c++) w += F3[(i * nf + s) * 3 + c] * F3[(i * nf + u) * 3 + c];
          }
          O.O[o3 + m] = dth * w;
          O.O[o0 + m] = dth * v;
        }
      }
    V Q1(N * nf * 3, 0.0), Q0(N * nf, 0.0), Hi(N * nf * 6, 0.0);
    for (int i = 0; i < N; i++)
      for (int s = 0; s < nf; s++)
        for (int u = 0; u < nf; u++) {
          Q0[i * nf + s] += C0[s * nf + u] * A3[i * nf + u];
          for (int c = 0; c < 3; c++) Q1[(i * nf + s) * 3 + c] += C1[s * nf + u] * F3[(i * nf + u) * 3 + c];
        }
    for (int i = 0; i < N; i++)
      for (int f = 0; f < nf; f++) {
        int s = f % S;
        l3 -= 2 * g.G2[s] * Q0[i * nf + f] * A3[i * nf + f];
        for (int c = 0; c < 3; c++) l3 -= 2 * g.G2[s] * Q1[(i * nf + f) * 3 + c] * F3[(i * nf + f) * 3 + c];
      }
    for (int z = 0; z < np2; z++) {
      int i = pairs[z][0], j = pairs[z][1], ty = pairs[z][2];
      for (int s = 0; s < S; s++) {
        int f = ty * S + s;
        const D *v = &VV[((size_t)z * S + s) * 3], *H = &HH[((size_t)z * sH + s) * 6];
        for (int c = 0; c < 6; c++) {
          Hi[(i * nf + f) * 6 + c] += kk[s] * H[c];
          Hi[(j * nf + f) * 6 + c] += kk[s] * H[c];
        }
        for (int b_ = 0; b_ < 3; b_++) {
          D x = 0;
          for (int a_ = 0; a_ < 3; a_++) x += kk[s] * H[S6[a_][b_]] * (Q1[(i * nf + f) * 3 + a_] - Q1[(j * nf + f) * 3 + a_]);
          x -= kk[s] * v[b_] * (Q0[i * nf + f] + Q0[j * nf + f]);
          g3[3 * i + b_] += x;
          g3[3 * j + b_] -= x;
        }
        if (wantL)
          for (int u = 0; u < S; u++) {
            int f2 = ty * S + u;
            const D *H2_ = &HH[((size_t)z * sH + u) * 6], *v2 = &VV[((size_t)z * S + u) * 3];
            D t = H[0] * H2_[0] + H[3] * H2_[3] + H[5] * H2_[5] + 2 * (H[1] * H2_[1] + H[2] * H2_[2] + H[4] * H2_[4]),
              w = v[0] * v2[0] + v[1] * v2[1] + v[2] * v2[2];
            l3 += 2 * kk[s] * kk[u] * (C1[f * nf + f2] * t + C0[f * nf + f2] * w);
          }
      }
    }
    if (wantL)
      for (int i = 0; i < N; i++)
        for (int f = 0; f < nf; f++)
          for (int f2 = 0; f2 < nf; f2++) {
            const D *H = &Hi[(i * nf + f) * 6], *H2_ = &Hi[(i * nf + f2) * 6], *v = &F3[(i * nf + f) * 3], *v2 = &F3[(i * nf + f2) * 3];
            l3 += C1[f * nf + f2] * (H[0] * H2_[0] + H[3] * H2_[3] + H[5] * H2_[5] + 2 * (H[1] * H2_[1] + H[2] * H2_[2] + H[4] * H2_[4])) +
                   C0[f * nf + f2] * kk[f % S] * kk[f2 % S] * (v[0] * v2[0] + v[1] * v2[1] + v[2] * v2[2]);
          }
    for (int e = 0; e < N3; e++) {
      gr[e] += dth * g3[e];
      sq += g3[e] * g3[e];
    }
    lap += dth * l3 - (top > 0 ? 2 * th * dth / top * sq : 0);
    if (wantO && top > 0) O.O[oC] = N * (th - U3 / top * dth);
  }
  // ---- derivatives of 1+P with respect to the exponents alpha_m(i)=k_m.X_i, beta_m(i)=k_m.Z_i.k_m, then of everything with respect to X and Z
  static thread_local V Ur, Ui;
  Ur.assign(N * std::max(1, H2), 0.0);
  Ui = Ur;
  V f(N3, 0.0), gP(N3, 0.0), Y[2], pX(N3, 0.0), pZ(6 * N, 0.0), dXD(N3, 0.0), dZD(6 * N, 0.0);
  D lapP = 0;
  bool T = g.sT > 0;
  const bool need = T || H2;
  if (T) {
    AA.assign(np2 * 6, 0.0);
    for (int t = 0; t < 2; t++) Y[t].assign(3 * g.n[t] * g.n[t], 0.0);
    for (int z = 0; z < np2; z++) {
      int i = pairs[z][0], j = pairs[z][1], ty = pairs[z][2], t = sp(i), n = g.n[t], o = g.o[t], ii = i - o, jj = j - o;
      const D *x = &tau[z * 6], *G0 = &G[t][0];
      for (int a_ = 0; a_ < 3; a_++)
        for (int b_ = 0; b_ < 3; b_++) {
          D w = x[S6[a_][b_]];
          f[3 * i + a_] += w * gg[3 * j + b_];
          f[3 * j + a_] += w * gg[3 * i + b_];
          if (!ty) {
            Y[t][(a_ * n + jj) * n + ii] += w * G0[(b_ * n + jj) * n + ii];
            Y[t][(a_ * n + ii) * n + jj] += w * G0[(b_ * n + ii) * n + jj];
          }
          if (b_ >= a_) {
            D v = .5 * (gg[3 * i + a_] * gg[3 * j + b_] + gg[3 * i + b_] * gg[3 * j + a_]);
            if (!ty) v -= .5 * (G0[(a_ * n + ii) * n + jj] * G0[(b_ * n + jj) * n + ii] + G0[(b_ * n + ii) * n + jj] * G0[(a_ * n + jj) * n + ii]);
            AA[z * 6 + S6[a_][b_]] = v;
          }
        }
      if (wantO)
        for (int s = 0; s < g.sT; s++) {
          const D* H = &HH[((size_t)z * sH + s) * 6];
          D v = 0;
          for (int a_ = 0; a_ < 3; a_++)
            for (int b_ = 0; b_ < 3; b_++) v += H[S6[a_][b_]] * AA[z * 6 + S6[a_][b_]];
          O.O[oT + ty * g.sT + s] += v / q;
        }
      for (int a_ = 0; a_ < 3; a_++)
        for (int b_ = 0; b_ < 3; b_++)
          for (int c = 0; c < 3; c++) {
            D w = dt[z * 10 + S10(a_, b_, c)] * AA[z * 6 + S6[a_][b_]];
            gP[3 * i + c] += w;
            gP[3 * j + c] -= w;
          }
    }
  }
  if (H2 && wantO)
    for (auto& w : g.lifts) {
      int l = w.cL ? neg(w.l) : w.l, x = w.k * hE + w.K, y = l * hE + w.L;
      O.O[w.c] += 2 * w.w * iN / q * (Rr[w.t1][x] * Rr[w.t2][y] + (w.cL ? 1 : -1) * Ri[w.t1][x] * Ri[w.t2][y]);
    }
  for (int t = 0; t < 2; t++) {
    int n = g.n[t], o = g.o[t];
    if (!n) continue;
    V W(n * n, 0.0), qq(n * n, 0.0);
    const D* G0 = &G[t][0];
    if (T)
      for (int a_ = 0; a_ < 3; a_++)
        for (int i = 0; i < n; i++) {
          D x = f[3 * (o + i) + a_];
          for (int l = 0; l < n; l++) W[i * n + l] += x * G0[(a_ * n + i) * n + l];
          for (int j = 0; j < n; j++) {
            D y = Y[t][(a_ * n + i) * n + j];
            if (y != 0)
              for (int l = 0; l < n; l++) W[i * n + l] -= y * G0[(a_ * n + j) * n + l];
          }
        }  // W_il = f_i.G_il - sum_j Y_ij.G_jl
    if (H2) {
      for (int k = 0; k < n; k++)
        for (int j = 0; j < n; j++) {
          D x = Ar[t][k * n + j], y = Ai[t][k * n + j];
          const D *u = &Vr[t][k * hE], *v = &Vi[t][k * hE];
          D *z = &Ur[(o + j) * hE], *w = &Ui[(o + j) * hE];
          for (int m = 0; m < hE; m++) {
            z[m] += u[m] * x - v[m] * y;
            w[m] += u[m] * y + v[m] * x;
          }
        }
      for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++) {
          D x = 0;
          const D *u = &Ur[(o + j) * hE], *v = &Ui[(o + j) * hE], *e = &Er[(o + i) * hE], *w = &Ei[(o + i) * hE];
          for (int m = 0; m < hE; m++) x += u[m] * e[m] - v[m] * w[m];
          qq[i * n + j] = x;
        }
      for (int j = 0; j < n; j++)
        for (int m = 0; m < hE; m++) {
          int z = (o + j) * hE + m;
          D x = -(Ur[z] * Ei[z] + Ui[z] * Er[z]), y = -(Ur[z] * Er[z] - Ui[z] * Ei[z]);
          for (int c = 0; c < 3; c++) pX[3 * (o + j) + c] += x * kE[3 * m + c];
          for (int c = 0; c < 6; c++) pZ[6 * (o + j) + c] += y * kE6[6 * m + c];
        }
    }
    for (int m = 0; m < h[t]; m++) {
      const D *k = &kx[t][3 * m], *k6 = &kk6[t][6 * m], *Pp = &Pm[t][m * n * n], *Qq = &Qm[t][m * n * n];
      for (int l = 0; l < n; l++) {
        D x = 0, y = 0;
        if (T) {
          D fk = f[3 * (o + l)] * k[0] + f[3 * (o + l) + 1] * k[1] + f[3 * (o + l) + 2] * k[2];
          x = fk * Qq[l * n + l];
          y = -fk * Pp[l * n + l];
          for (int j = 0; j < n; j++) {
            D w = W[j * n + l], yk = k[0] * Y[t][j * n + l] + k[1] * Y[t][(n + j) * n + l] + k[2] * Y[t][(2 * n + j) * n + l];
            x -= Pp[l * n + j] * w + Qq[l * n + j] * yk;
            y -= Qq[l * n + j] * w - Pp[l * n + j] * yk;
          }
        }
        if (H2)
          for (int j = 0; j < n; j++) {
            x -= Pp[l * n + j] * qq[j * n + l];
            y -= Qq[l * n + j] * qq[j * n + l];
          }
        for (int c = 0; c < 3; c++) {
          pX[3 * (o + l) + c] += x * k[c];
          dXD[3 * (o + l) + c] += Pp[l * n + l] * k[c];
        }
        for (int c = 0; c < 6; c++) {
          pZ[6 * (o + l) + c] += y * k6[c];
          dZD[6 * (o + l) + c] += Qq[l * n + l] * k6[c];
        }
      }
    }
  }
  V& gD = O.gD;
  gD.assign(N3, 0.0);
  auto add = [&](V& to, D x, const D* u) {
    if (x == 0) return;
#pragma omp simd
    for (int e = 0; e < N3; e++) to[e] += x * u[e];
  };
  for (int u = 0; u < N3; u++) {
    add(gD, dXD[u], &dX[(size_t)u * N3]);
    add(gP, pX[u], &dX[(size_t)u * N3]);
  }
  if (g.sS)
    for (int u = 0; u < 6 * N; u++) {
      add(gD, dZD[u], &dZ[(size_t)u * N3]);
      add(gP, pZ[u], &dZ[(size_t)u * N3]);
    }
  for (int e = 0; e < N3; e++) gr[e] += gD[e];
  if (wantO)
    for (int i = 0; i < N; i++) {
      V w1(g.first[std::max(g.sB, g.sS)], 0.0), w2 = w1;
      int nk = w1.size();
      for (int c = 0; c < 3; c++) {
        D x = 2 * iN * (dXD[3 * i + c] + pX[3 * i + c] / q);
        const D* w = &u1[c * ng];
        for (int k = 0; k < nk; k++) w1[k] += x * w[k];
      }
      for (int c = 0; c < 6; c++) {
        D x = 2 * iN * (dZD[6 * i + c] + pZ[6 * i + c] / q);
        const D* w = &u2[c * ng];
        for (int k = 0; k < nk; k++) w2[k] += x * w[k];
      }
      for (int ty = 0; ty < 2; ty++) {
        const D *C = &cl[(i * 2 + ty) * ng], *Z = &sl[(i * 2 + ty) * ng];
        for (int s = 0; s < g.sB; s++) {
          D x = 0;
          for (int k = g.first[s]; k < g.first[s + 1]; k++) x += w1[k] * Z[k];
          O.O[oY + ty * g.sB + s] += x;
        }
        for (int s = 0; s < g.sS; s++) {
          D x = 0;
          for (int k = g.first[s]; k < g.first[s + 1]; k++) x += w2[k] * C[k];
          O.O[oS + ty * g.sS + s] += x;
        }
      }
    }
  if (wantO && S) {  // motion of three electrons
    V W(N3), WZ(6 * N);
    for (int e = 0; e < N3; e++) W[e] = dXD[e] + pX[e] / q;
    for (int e = 0; e < 6 * N; e++) WZ[e] = dZD[e] + pZ[e] / q;
    for (int i = 0; i < N; i++) {
      int m = 0;
      for (int f = 0; f < nf; f++) {
        const D* v = &F3[(i * nf + f) * 3];
        D x = W[3 * i] * v[0] + W[3 * i + 1] * v[1] + W[3 * i + 2] * v[2];
        for (int f2 = 0; f2 < nf; f2++) O.O[od3 + f * nf + f2] += x * A3[i * nf + f2];
        for (int f2 = f; f2 < nf; f2++, m++) {
          const D* w = &F3[(i * nf + f2) * 3];
          for (int c = 0; c < 6; c++) O.O[oz3 + m] += WZ[6 * i + c] * .5 * (v[I6[c][0]] * w[I6[c][1]] + v[I6[c][1]] * w[I6[c][0]]);
        }
      }
    }
    for (int z = 0; z < np2; z++) {
      int i = pairs[z][0], j = pairs[z][1], ty = pairs[z][2];
      for (int s = 0; s < S; s++) {
        const D* H = &HH[((size_t)z * sH + s) * 6];
        D y[3] = {0, 0, 0};
        for (int a_ = 0; a_ < 3; a_++)
          for (int b_ = 0; b_ < 3; b_++) y[a_] += H[S6[a_][b_]] * (W[3 * i + b_] - W[3 * j + b_]);
        for (int f2 = 0; f2 < nf; f2++) {
          const D *v = &F3[(i * nf + f2) * 3], *w = &F3[(j * nf + f2) * 3];
          O.O[or3 + (ty * S + s) * nf + f2] += y[0] * (v[0] - w[0]) + y[1] * (v[1] - w[1]) + y[2] * (v[2] - w[2]);
        }
      }
    }
  }
  if (wantL) {
    static thread_local V da, db, ea, eb, K, Mx, R, R0, LG, Gx2[2], LG2[2], cr, ci_, dRr[2], dRi[2];
    D dl = 0;
    V LGd(N3, 0.0), gge;
    if (T) gge.assign((size_t)N3 * N3, 0.0);
    auto dot_ = [](const D* x, const D* y, size_t M) {
      D z = 0;
#pragma omp simd reduction(+ : z)
      for (size_t e = 0; e < M; e++) z += x[e] * y[e];
      return z;
    };
    auto dot = [&](const D* x, const D* y) {
      D z = 0;
#pragma omp simd reduction(+ : z)
      for (int e = 0; e < N3; e++) z += x[e] * y[e];
      return z;
    };
    for (int t = 0; t < 2; t++) {
      int n = g.n[t], o = g.o[t], Hh = h[t], nn = n * n;
      if (!n) continue;
      const D* G0 = &G[t][0];
      // gradients of the exponents: from those of X and Z
      auto expo = [&](int M, const V& k, const V& k6, V& A_, V& B_) {
        A_.assign((size_t)n * M * N3, 0.0);
        B_.assign((size_t)n * M * N3, 0.0);
        for (int i = 0; i < n; i++)
          for (int m = 0; m < M; m++) {
            D *x = &A_[((size_t)i * M + m) * N3], *y = &B_[((size_t)i * M + m) * N3];
            for (int c = 0; c < 3; c++) {
              D w = k[3 * m + c];
              const D* u = &dX[(size_t)(3 * (o + i) + c) * N3];
              if (w != 0)
#pragma omp simd
                for (int e = 0; e < N3; e++) x[e] += w * u[e];
            }
            if (g.sS)
              for (int c = 0; c < 6; c++) {
                D w = k6[6 * m + c];
                const D* u = &dZ[(size_t)(6 * (o + i) + c) * N3];
                if (w != 0)
#pragma omp simd
                  for (int e = 0; e < N3; e++) y[e] += w * u[e];
              }
          }
      };
      expo(Hh, kx[t], kk6[t], da, db);
      R.assign(nn, 0.0);
      if (T) LG.assign(3 * nn, 0.0);
      for (int i = 0; i < n; i++)
        for (int m = 0; m < Hh; m++) {
          const D *x_ = &da[((size_t)i * Hh + m) * N3], *y_ = &db[((size_t)i * Hh + m) * N3];
          D a2 = dot(x_, x_), b2 = dot(y_, y_), ab = dot(x_, y_), l1 = 0, l2 = 0;
          for (int c = 0; c < 3; c++) l1 += kx[t][3 * m + c] * LX[3 * (o + i) + c];
          for (int c = 0; c < 6; c++) l2 += kk6[t][6 * m + c] * LZ[6 * (o + i) + c];
          D x = l1 - 2 * ab, y = l2 + a2 - b2;
          const D *Pp = &Pm[t][(m * n + i) * n], *Qq = &Qm[t][(m * n + i) * n];
          for (int j = 0; j < n; j++) R[i * n + j] += x * Pp[j] + y * Qq[j];
          if (T)
            for (int a_ = 0; a_ < 3; a_++) {
              D k = kx[t][3 * m + a_];
              if (k != 0)
                for (int j = 0; j < n; j++) LG[(a_ * n + i) * n + j] += k * (x * Qq[j] - y * Pp[j]);
            }
        }
      for (int i = 0; i < n; i++) dl += R[i * n + i];
      R0 = R;
      // K_e = (d_e Phi) A, all e of one element next to each other: [i][j][e]; Mx the same with one more derivative: [a][i][j][e]
      const size_t row = (size_t)n * N3;
      K.assign((size_t)n * row, 0.0);
      if (T) Mx.assign((size_t)3 * n * row, 0.0);
      static thread_local V c1, c2, KT, KK, MK;
      c1.resize(n * Hh);
      c2.resize(n * Hh);
      for (int i = 0; i < n; i++) {
        const D *x = &da[(size_t)i * Hh * N3], *y = &db[(size_t)i * Hh * N3];
        for (int j = 0; j < n; j++)
          for (int m = 0; m < Hh; m++) {
            c1[j * Hh + m] = Pm[t][(m * n + i) * n + j];
            c2[j * Hh + m] = Qm[t][(m * n + i) * n + j];
          }
        axpys(n, Hh, N3, &c1[0], Hh, x, N3, &K[i * row], N3, 1);
        if (g.sS) axpys(n, Hh, N3, &c2[0], Hh, y, N3, &K[i * row], N3, 1);
        if (T)
          for (int a_ = 0; a_ < 3; a_++) {
            for (int j = 0; j < n; j++)
              for (int m = 0; m < Hh; m++) {
                D k = kx[t][3 * m + a_];
                c1[j * Hh + m] = k * Qm[t][(m * n + i) * n + j];
                c2[j * Hh + m] = -k * Pm[t][(m * n + i) * n + j];
              }
            D* z = &Mx[(size_t)(a_ * n + i) * row];
            axpys(n, Hh, N3, &c1[0], Hh, x, N3, z, N3, 1);
            if (g.sS) axpys(n, Hh, N3, &c2[0], Hh, y, N3, z, N3, 1);
          }
      }
      KT.resize((size_t)n * row);
      for (int l = 0; l < n; l++)
        for (int j = 0; j < n; j++) std::copy(&K[(size_t)(l * n + j) * N3], &K[(size_t)(l * n + j) * N3] + N3, &KT[(size_t)(j * n + l) * N3]);
      if (!need) {
        for (int i = 0; i < n; i++) dl -= dot_(&K[i * row], &KT[i * row], row);
        continue;
      }
      KK.assign(nn, 0.0);
      gram(n, n, row, &K[0], row, &KT[0], row, &KK[0], n, 1);
      for (int i = 0; i < nn; i++) R[i] -= 2 * KK[i];
      for (int i = 0; i < n; i++) dl -= KK[i * n + i];
      if (T) {
        MK.assign(3 * nn, 0.0);
        gram(3 * n, n, row, &Mx[0], row, &KT[0], row, &MK[0], n, 1);
        for (int i = 0; i < 3 * nn; i++) LG[i] -= 2 * MK[i];
        Gx2[t].assign(Mx.begin(), Mx.end());
        axpys(3 * n, n, row, G0, n, &K[0], row, &Gx2[t][0], row, -1);
        for (int a_ = 0; a_ < 3; a_++)
          for (int i = 0; i < n; i++) {
            const D* z = &Gx2[t][(size_t)((a_ * n + i) * n + i) * N3];
            std::copy(z, z + N3, &gge[(size_t)(3 * (o + i) + a_) * N3]);
          }
        axpys(3 * n, n, n, G0, n, &R[0], n, &LG[0], n, -1);
        for (int a_ = 0; a_ < 3; a_++)
          for (int i = 0; i < n; i++) LGd[3 * (o + i) + a_] = LG[(a_ * n + i) * n + i];
        LG2[t] = LG;
      }
      if (H2) {  // lifts: chi_e(j,K) = d_e phi_K(j) - sum_i K_e,ji phi_K(i);  d_e R = A chi_e;  lap R = A eta
        const size_t rw = (size_t)hE * N3;
        expo(hE, kE, kE6, ea, eb);
        cr.assign((size_t)n * rw, 0.0);
        ci_.assign((size_t)n * rw, 0.0);
        static thread_local V et, eu, ct, cu, nr, ni, er0, ei0;
        et.resize(hE * n);
        eu.resize(hE * n);
        for (int m = 0; m < hE; m++)
          for (int i = 0; i < n; i++) {
            et[m * n + i] = Er[(o + i) * hE + m];
            eu[m * n + i] = Ei[(o + i) * hE + m];
          }
        for (int j = 0; j < n; j++) {
          for (int m = 0; m < hE; m++) {
            D *x = &cr[((size_t)j * hE + m) * N3], *y = &ci_[((size_t)j * hE + m) * N3];
            const D *u = &ea[((size_t)j * hE + m) * N3], *v = &eb[((size_t)j * hE + m) * N3];
            D er = Er[(o + j) * hE + m], ei = Ei[(o + j) * hE + m];
#pragma omp simd
            for (int e = 0; e < N3; e++) {
              x[e] = -ei * u[e] - er * v[e];
              y[e] = er * u[e] - ei * v[e];
            }
          }
          axpys(hE, n, N3, &et[0], n, &K[j * row], N3, &cr[j * rw], N3, -1);
          axpys(hE, n, N3, &eu[0], n, &K[j * row], N3, &ci_[j * rw], N3, -1);
        }
        ct.resize((size_t)hE * row);
        cu.resize((size_t)hE * row);
        for (int m = 0; m < hE; m++)
          for (int i = 0; i < n; i++) {
            const D *x = &cr[((size_t)i * hE + m) * N3], *y = &ci_[((size_t)i * hE + m) * N3];
            std::copy(x, x + N3, &ct[(size_t)(m * n + i) * N3]);
            std::copy(y, y + N3, &cu[(size_t)(m * n + i) * N3]);
          }
        nr.assign(n * hE, 0.0);
        ni.assign(n * hE, 0.0);
        gram(n, hE, row, &K[0], row, &ct[0], row, &nr[0], hE, -2);
        gram(n, hE, row, &K[0], row, &cu[0], row, &ni[0], hE, -2);
        axpys(n, n, hE, &R0[0], n, &Er[o * hE], hE, &nr[0], hE, -1);
        axpys(n, n, hE, &R0[0], n, &Ei[o * hE], hE, &ni[0], hE, -1);
        for (int j = 0; j < n; j++)
          for (int m = 0; m < hE; m++) {
            const D *u = &ea[((size_t)j * hE + m) * N3], *v = &eb[((size_t)j * hE + m) * N3];
            D l1 = 0, l2 = 0;
            for (int c = 0; c < 3; c++) l1 += kE[3 * m + c] * LX[3 * (o + j) + c];
            for (int c = 0; c < 6; c++) l2 += kE6[6 * m + c] * LZ[6 * (o + j) + c];
            D x = -l2 + dot(v, v) - dot(u, u), y = l1 - 2 * dot(u, v), er = Er[(o + j) * hE + m], ei = Ei[(o + j) * hE + m];
            lapP += Ur[(o + j) * hE + m] * (nr[j * hE + m] + er * x - ei * y) - Ui[(o + j) * hE + m] * (ni[j * hE + m] + er * y + ei * x);
          }
        dRr[t].assign((size_t)n * rw, 0.0);
        dRi[t].assign((size_t)n * rw, 0.0);
        axpys(n, n, rw, &Ar[t][0], n, &cr[0], rw, &dRr[t][0], rw, 1);
        axpys(n, n, rw, &Ai[t][0], n, &ci_[0], rw, &dRr[t][0], rw, -1);
        axpys(n, n, rw, &Ar[t][0], n, &ci_[0], rw, &dRi[t][0], rw, 1);
        axpys(n, n, rw, &Ai[t][0], n, &cr[0], rw, &dRi[t][0], rw, 1);
      }
    }
    lap += dl;
    if (H2)
      for (auto& w : g.lifts) {
        D c = 2 * w.w * p[w.c] * iN;
        if (c == 0) continue;
        int l = w.cL ? neg(w.l) : w.l;
        size_t x = ((size_t)w.k * hE + w.K) * N3, y = ((size_t)l * hE + w.L) * N3;
        lapP += 2 * c * (dot(&dRr[w.t1][x], &dRr[w.t2][y]) + (w.cL ? 1 : -1) * dot(&dRi[w.t1][x], &dRi[w.t2][y]));
      }
    if (T) {
      for (int e = 0; e < N3; e++) lapP += f[e] * LGd[e];
      for (int z = 0; z < np2; z++) {
        int i = pairs[z][0], j = pairs[z][1], ty = pairs[z][2], t = sp(i), n = g.n[t], o = g.o[t], ii = i - o, jj = j - o;
        const D *x = &tau[z * 6], *d3 = &dt[z * 10], *G0 = &G[t][0];
        for (int a_ = 0; a_ < 3; a_++)
          for (int b_ = 0; b_ < 3; b_++) {
            int m = S6[a_][b_];
            lapP += lt[z * 6 + m] * AA[z * 6 + m];
            const D *u = &gge[(size_t)(3 * i + a_) * N3], *v = &gge[(size_t)(3 * j + b_) * N3];
            lapP += 2 * x[m] * dot(u, v);
            for (int c = 0; c < 3; c++)
              lapP += 2 * d3[S10(a_, b_, c)] * ((u[3 * i + c] - u[3 * j + c]) * gg[3 * j + b_] + gg[3 * i + a_] * (v[3 * i + c] - v[3 * j + c]));
            if (!ty) {
              D gij = G0[(a_ * n + ii) * n + jj], gji = G0[(b_ * n + jj) * n + ii];
              lapP -= x[m] * (LG2[t][(a_ * n + ii) * n + jj] * gji + gij * LG2[t][(b_ * n + jj) * n + ii]);
              const D *pa = &Gx2[t][(size_t)((a_ * n + ii) * n + jj) * N3], *pb = &Gx2[t][(size_t)((b_ * n + jj) * n + ii) * N3];
              lapP -= 2 * x[m] * dot(pa, pb);
              for (int c = 0; c < 3; c++)
                lapP -= 2 * d3[S10(a_, b_, c)] * ((pa[3 * i + c] - pa[3 * j + c]) * gji + gij * (pb[3 * i + c] - pb[3 * j + c]));
            }
          }
      }
    }
  }
  D g2 = 0, gp = 0;
  for (int e = 0; e < N3; e++) {
    D x = gP[e] / q;
    gp += x * x;
    gr[e] += x;
    g2 += gr[e] * gr[e];
  }
  O.lap = lap + lapP / q - gp;
  O.el = wantL ? -.5 * (O.lap + g2) / g.rs / g.rs + g.potential(r) / g.rs : 0;
}
// With pair motion psi stays finite where a determinant vanishes, but the formulas above divide by that determinant and lose their digits
// within about 1e-4 of such a surface. psi and H psi are smooth there: take them from six points on a line across it (error of order h^6).
void WF::full(const D* r, Out& O, bool wantO, bool wantL) {
  raw(r, O, wantO, wantL);
  if (g.sT == 0 && !hE) return;
  D f = 0;
  for (D x : O.gD) f += x * x;
  f = std::sqrt(f);
  if (!(f > 300)) return;
  const D H = .01;
  static const D cf[6] = {1. / 20, -6. / 20, 15. / 20, 15. / 20, -6. / 20, 1. / 20};
  static const int st[6] = {-3, -2, -1, 1, 2, 3};
  V q(N3), Gr(N3, 0.0);
  D a_ = 0, b_ = 0, ref = 0;
  Out z;
  for (int k = 0; k < 6; k++) {
    for (int e = 0; e < N3; e++) q[e] = r[e] + st[k] * H * O.gD[e] / f;
    raw(&q[0], z, false, wantL);
    if (!k) ref = z.ln;
    D w = cf[k] * z.sign * std::exp(z.ln - ref);
    a_ += w;
    b_ += w * z.el;
    for (int e = 0; e < N3; e++) Gr[e] += w * z.grad[e];
  }
  D g2 = 0;
  for (int e = 0; e < N3; e++) {
    O.grad[e] = Gr[e] / a_;
    g2 += O.grad[e] * O.grad[e];
  }
  O.ln = ref + std::log(std::fabs(a_));
  O.sign = a_ < 0 ? -1 : 1;
  if (wantL) {
    O.el = b_ / a_;
    O.lap = -2 * g.rs * g.rs * (O.el - g.potential(r) / g.rs) - g2;
  }
  fixed++;
}
