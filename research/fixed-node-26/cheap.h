// The factor's energy for phi = e^U D, U = pair functions and shells (see cheap.py), in one pass over the pairs:
// complete = false: B = V - K (lap U + |grad U|^2 + 2 grad U . grad log|D|).  complete = true: the local energy E = B -
// K (lap log|D| + |grad log|D||^2). par: [L, k, rs, nsh, norb, nv, v0, u[7][2], h[7][2], p[8], ps[8], flow[2], b[7],
// ripples[13][2] (powers of q = -2 br tau times e^{-q / 2}), br] then nsh x (a, b, shell), norb x (qx, qy, weight), nv
// x (a, b, c), and [0] or [1, three-electron field of phi: 4 x (g like, g unlike, v like, v unlike, v mixed, t like, t
// unlike, t mixed), 8 shells, constant]. cos and sin of (a k x + b k y) for all electrons and small integers a >= 0, b,
// from products of the first harmonics
struct Harmonics {
  alignas(64) double C[8][N], S[8][N], D[8][N], F[8][N];
  void fill(const double *sx, const double *cx, const double *sy, const double *cy) {
    Fast::powers(cx, sx, 7, C, S);
    Fast::powers(cy, sy, 7, D, F);
  }
  void wave(int a, int b, double *c, double *s) const {
    const double g = b < 0 ? -1 : 1, *p = C[a], *q = S[a], *u = D[std::abs(b)], *v = F[std::abs(b)];
#pragma omp simd
    for (int i = 0; i < N; i++) {
      c[i] = p[i] * u[i] - g * q[i] * v[i];
      s[i] = q[i] * u[i] + g * p[i] * v[i];
    }
  }
  void sums(int a, int b, double &c, double &s) const {
    const double g = b < 0 ? -1 : 1, *p = C[a], *q = S[a], *u = D[std::abs(b)], *v = F[std::abs(b)];
    double x = 0, y = 0;
#pragma omp simd reduction(+ : x, y)
    for (int i = 0; i < N; i++) {
      x += p[i] * u[i] - g * q[i] * v[i];
      y += q[i] * u[i] + g * p[i] * v[i];
    }
    c = x;
    s = y;
  }
};
struct Cheap {
  double L, k, rs, v0, u[2][7], h[2][7], p[8], ps[8], fl[2], b[7], rp[2][13], br, K;
  bool rippled = false;
  int nsh, norb, nv;
  const double *sh, *orb, *pot, *fld;
  mutable vector<double> M, Bi;
  // left by the last call: the gradient gd of log|D|, its square gd2, near = sqrt(sum_i |gd_i|^4), which the few
  // electrons next to a zero dominate, and after a complete call the part of the local energy that diverges at the
  // zeros
  mutable double gd[H], gd2 = 0, near = 0, nodal = 0;
  Cheap(const double *a) {
    L = a[0];
    k = a[1];
    rs = a[2];
    nsh = int(a[3]);
    norb = int(a[4]);
    nv = int(a[5]);
    v0 = a[6];
    a += 7;
    K = 5e5 / N / (rs * rs);
    for (int w = 0; w < 7; w++)
      for (int s = 0; s < 2; s++) {
        u[s][w] = a[2 * w + s];
        h[s][w] = a[14 + 2 * w + s];
      }
    a += 28;
    std::copy(a, a + 8, p);
    std::copy(a + 8, a + 16, ps);
    fl[0] = a[16];
    fl[1] = a[17];
    std::copy(a + 18, a + 25, b);
    a += 25;
    for (int n = 0; n < 13; n++)
      for (int s = 0; s < 2; s++) rippled |= (rp[s][n] = a[2 * n + s]) != 0;
    br = a[26];
    a += 27;
    sh = a;
    orb = sh + 3 * nsh;
    pot = orb + 3 * norb;
    fld = pot + 3 * nv;
    fld = *fld ? fld + 1 : nullptr;
    M.resize(U * U);
    Bi.resize(U * U);
  }
  // capped three-electron field: adds its gradient to F and its Laplacian to lap (formulas as in cheap.py, field_all)
  struct Pairs {
    alignas(64) double X[N][N], Y[N][N], x1[N][N], y1[N][N], x2[N][N], y2[N][N], ss[N][N], lt[N][N], e[4][N][N];
  };
  void field(const Pairs &P, const Harmonics &W, double *F, double &lap) const {
    static const double fb[4] = {-1 / sq(.48), -1 / sq(.68), -1 / sq(.95), -1 / sq(1.35)};
    alignas(64) double lk[N], ZX[N], ZY[N];
    double A = fld[40], la = 0, gx[N] = {}, gy[N] = {}, bx[N] = {}, by[N] = {};
    for (int i = 0; i < N; i++) {
      const double *X = P.X[i], *Y = P.Y[i], *X1 = P.x1[i], *Y1 = P.y1[i], *X2 = P.x2[i], *Y2 = P.y2[i], *ss = P.ss[i],
                   *lt = P.lt[i];
      alignas(64) double ps[N] = {}, pq[N] = {}, pl[N] = {}, U0[4][N] = {}, U1[4][N] = {}, U2[4][N] = {};
      for (int j = 0; j < N; j++) lk[j] = (i < U) == (j < U);
      for (int l = 0; l < 4; l++) {
        const double *q = fld + 8 * l, *g = P.e[l][i], b = fb[l];
        double z[8], z0 = 0, z1 = 0, z2 = 0, z3 = 0, z4 = 0, z5 = 0, z6 = 0, z7 = 0, sm = 0;
#pragma omp simd reduction(+ : z0, z1, z2, z3, z4, z5, z6, z7, sm)
        for (int j = 0; j < N; j++) {
          const double u = g[j] * lk[j], v = g[j] - u, t3 = .5 * (X[j] * X[j] - Y[j] * Y[j]), t4 = X[j] * Y[j],
                       m = 1 - lk[j], cg = lk[j] * q[0] + m * q[1], cv = lk[j] * q[2] + m * q[3],
                       ct = lk[j] * q[5] + m * q[6], G2 = g[j] * g[j];
          z0 += u * X[j];
          z1 += v * X[j];
          z2 += u * Y[j];
          z3 += v * Y[j];
          z4 += u * t3;
          z5 += v * t3;
          z6 += u * t4;
          z7 += v * t4;
          const double h = -2 * cv * ss[j] - ct * ss[j] * ss[j], h1 = -2 * cv - 2 * ct * ss[j], qx = 2 * X[j] * X1[j],
                       qy = 2 * Y[j] * Y1[j], lss = 2 * (X1[j] * X1[j] + X[j] * X2[j] + Y1[j] * Y1[j] + Y[j] * Y2[j]);
          sm += cg * g[j] + G2 * h;
          ps[j] += cg * b * g[j] + 2 * b * G2 * h;
          pq[j] += G2 * h1;
          pl[j] += cg * g[j] * (b * lt[j] + b * b * ss[j]) +
                   G2 * (4 * b * b * h * ss[j] + 2 * b * h * lt[j] + 4 * b * h1 * (X[j] * qx + Y[j] * qy) -
                         2 * ct * (qx * qx + qy * qy) + h1 * lss);
        }
        z[0] = z0;
        z[1] = z1;
        z[2] = z2;
        z[3] = z3;
        z[4] = z4;
        z[5] = z5;
        z[6] = z6;
        z[7] = z7;
        A += .5 * sm;
        for (int t = 0; t < 4; t++) {
          const double m = t < 2 ? 1 : 2, *w = q + (t < 2 ? 2 : 5), a0 = m * w[0], a1 = m * w[1], a2 = m * w[2],
                       Ws = 2 * (a0 * z[2 * t] + a2 * z[2 * t + 1]), Wd = 2 * (a2 * z[2 * t] + a1 * z[2 * t + 1]);
          A += .5 * (Ws * z[2 * t] + Wd * z[2 * t + 1]);
          double sx = 0, dx = 0, sy = 0, dy = 0, ds = 0, dd = 0, *u0 = U0[t], *u1 = U1[t], *u2 = U2[t];
#pragma omp simd reduction(+ : sx, dx, sy, dy, ds, dd)
          for (int j = 0; j < N; j++) {
            const double T = t == 0   ? X[j]
                             : t == 1 ? Y[j]
                             : t == 2 ? .5 * (X[j] * X[j] - Y[j] * Y[j])
                                      : X[j] * Y[j],
                         Tx = t == 0   ? X1[j]
                              : t == 1 ? 0
                              : t == 2 ? X[j] * X1[j]
                                       : X1[j] * Y[j],
                         Ty = t == 0   ? 0
                              : t == 1 ? Y1[j]
                              : t == 2 ? -Y[j] * Y1[j]
                                       : X[j] * Y1[j];
            const double u = g[j] * lk[j], v = g[j] - u, W = Ws * u + Wd * v, Dx = b * T * X[j] + Tx,
                         Dy = b * T * Y[j] + Ty;
            u0[j] += W;
            u1[j] += b * W;
            u2[j] += b * b * W;
            sx += u * Dx;
            dx += v * Dx;
            sy += u * Dy;
            dy += v * Dy;
            ds += u * u * (Dx * Dx + Dy * Dy);
            dd += v * v * (Dx * Dx + Dy * Dy);
          }
          la += 2 * (a0 * (ds + sx * sx + sy * sy) + a1 * (dd + dx * dx + dy * dy) + 2 * a2 * (sx * dx + sy * dy));
        }
      }
      double fx = 0, fy = 0, s = 0;
#pragma omp simd reduction(+ : fx, fy, s)
      for (int j = 0; j < N; j++) {
        const double T2 = .5 * (X[j] * X[j] - Y[j] * Y[j]), T3 = X[j] * Y[j],
                     t = U1[0][j] * X[j] + U1[1][j] * Y[j] + U1[2][j] * T2 + U1[3][j] * T3, qx = 2 * X[j] * X1[j],
                     qy = 2 * Y[j] * Y1[j];
        const double tx = U0[0][j] * X1[j] + U0[2][j] * X[j] * X1[j] + U0[3][j] * X1[j] * Y[j],
                     ty = U0[1][j] * Y1[j] - U0[2][j] * Y[j] * Y1[j] + U0[3][j] * X[j] * Y1[j], zx = t * X[j] + tx,
                     zy = t * Y[j] + ty;
        fx += ps[j] * X[j] + pq[j] * qx + zx;
        fy += ps[j] * Y[j] + pq[j] * qy + zy;
        ZX[j] = zx;
        ZY[j] = zy;
        const double tt = U2[0][j] * X[j] + U2[1][j] * Y[j] + U2[2][j] * T2 + U2[3][j] * T3,
                     sT = U1[0][j] * X[j] * X1[j] + U1[1][j] * Y[j] * Y1[j] +
                          U1[2][j] * (X[j] * X[j] * X1[j] - Y[j] * Y[j] * Y1[j]) +
                          U1[3][j] * X[j] * Y[j] * (X1[j] + Y1[j]);
        s += pl[j] + 2 * (t * lt[j] + tt * ss[j] + U0[0][j] * X2[j] + U0[1][j] * Y2[j] +
                          U0[2][j] * (X1[j] * X1[j] + X[j] * X2[j] - Y1[j] * Y1[j] - Y[j] * Y2[j]) +
                          U0[3][j] * (X2[j] * Y[j] + X[j] * Y2[j]) + 2 * sT);
      }
      gx[i] += fx;
      gy[i] += fy;
      la += s;
#pragma omp simd
      for (int j = 0; j < N; j++) {
        bx[j] += ZX[j];
        by[j] += ZY[j];
      }
    }
    for (int q = 0; q < nsh; q++) {
      const double wf = fld[32 + int(sh[3 * q + 2])];
      if (!wf) continue;
      const double qx = k * sh[3 * q], qy = k * sh[3 * q + 1];
      alignas(64) double c[N], s[N];
      double a = 0, d = 0;
      W.wave(int(sh[3 * q]), int(sh[3 * q + 1]), c, s);
      for (int i = 0; i < N; i++) {
        a += c[i];
        d += s[i];
      }
      A += wf * (a * a + d * d - N);
      la -= 2 * (qx * qx + qy * qy) * wf * (a * a + d * d - N);
      for (int i = 0; i < N; i++) {
        const double t = 2 * wf * (d * c[i] - a * s[i]);
        gx[i] += t * qx;
        gy[i] += t * qy;
      }
    }
    const double r = A / 1.5, r2 = r * r, z = 1 + r2 * r2 * r2, d1 = std::pow(z, -7. / 6);
    double g2 = 0;
    for (int i = 0; i < N; i++) {
      const double a = gx[i] - bx[i], b = gy[i] - by[i];
      g2 += a * a + b * b;
      F[2 * i] += d1 * a;
      F[2 * i + 1] += d1 * b;
    }
    lap += d1 * la - 7 * r2 * r2 * r / 1.5 * std::pow(z, -13. / 6) * g2;
  }
  // returns B; g = grad log phi, g2 = |g|^2
  // one spin with its own matrix of plane waves: electrons first .. first + m - 1, c and s = cos and sin of the waves
  // at the moved positions.  Gradient of log|det| into Gy and, if Hy is given, its second derivatives into Hy
  void block(const Gas &G, const double *c, const double *s, int first, int m, double *Gy, double *Hy) const {
    if (!m) return;
    static thread_local vector<double> A, I, D;
    A.assign(m * m, 1.);
    for (int i = 0; i < m; i++)
      for (int q = 1; q <= (m - 1) / 2; q++) {
        A[i * m + 2 * q - 1] = c[(first + i) * norb + q];
        A[i * m + 2 * q] = s[(first + i) * norb + q];
      }
    double ld, sg;
    G.inverse(A, I, ld, sg, m);  // I A = 1
    D.assign(2 * m * m, 0.);     // D[a][i][j] = sum_q (d_a A_iq) I_qj
    for (int i = 0; i < m; i++)
      for (int q = 1; q <= (m - 1) / 2; q++) {
        const double ci = c[(first + i) * norb + q], si = s[(first + i) * norb + q], *z = &I[(2 * q - 1) * m];
        for (int a = 0; a < 2; a++) {
          double *d = &D[(a * m + i) * m];
          const double w = orb[3 * q + a];
#pragma omp simd
          for (int j = 0; j < m; j++) d[j] += w * (ci * z[m + j] - si * z[j]);
        }
      }
    for (int i = 0; i < m; i++)
      for (int a = 0; a < 2; a++) Gy[2 * (first + i) + a] = D[(a * m + i) * m + i];
    if (!Hy) return;
    for (int i = 0; i < m; i++)
      for (int a = 0; a < 2; a++) {
        double *h = Hy + (2 * (first + i) + a) * H + 2 * first;
        for (int j = 0; j < m; j++)
          for (int b_ = 0; b_ < 2; b_++) h[2 * j + b_] = -D[(a * m + i) * m + j] * D[(b_ * m + j) * m + i];
        for (int q = 1; q <= (m - 1) / 2; q++) {
          const double t =
              c[(first + i) * norb + q] * I[(2 * q - 1) * m + i] + s[(first + i) * norb + q] * I[2 * q * m + i];
          for (int b_ = 0; b_ < 2; b_++) h[2 * i + b_] -= orb[3 * q + a] * orb[3 * q + b_] * t;
        }
      }
  }
  double operator()(const Gas &G, const double *x, double *g, double &g2, bool complete) const {
    alignas(64) double sx[N], sy[N], cx[N], cy[N], h1[N][N], SX[N][N], SY[N][N], ZX[N][N], ZY[N][N], y[H], F[H], Gy[H],
        LY[H];
    static thread_local Harmonics W;
#pragma omp simd
    for (int i = 0; i < N; i++) {
      sx[i] = std::sin(k * x[2 * i]);
      cx[i] = std::cos(k * x[2 * i]);
      sy[i] = std::sin(k * x[2 * i + 1]);
      cy[i] = std::cos(k * x[2 * i + 1]);
    }
    W.fill(sx, cx, sy, cy);
    double lap = 0, V = 0;
    const double ik = 1 / k, ik2 = ik * ik;
    static thread_local std::unique_ptr<Pairs> own;
    if (fld && !own) own.reset(new Pairs);
    Pairs *Q = fld ? own.get() : nullptr;
    for (int i = 0; i < N; i++) {
      double fx = 0, fy = 0, l = 0, mx = 0, my = 0, v = 0, lx = 0, lyy = 0;
      const double xi = x[2 * i], yi = x[2 * i + 1], sxi = sx[i], cxi = cx[i], syi = sy[i], cyi = cy[i], iL = 1 / L,
                   k2 = k * k, k3 = k2 * k;
      alignas(64) double lk[N], on[N], ta[N], snx[N], csx[N], sny[N], csy[N], bx[N], by[N], zx[N], zy[N], a2[N],
          f1[N] = {}, f2[N] = {}, e0[N] = {}, e1[N] = {}, e2[N] = {}, *ax = SX[i], *ay = SY[i];
      for (int j = 0; j < N; j++) {
        lk[j] = (i < U) == (j < U);
        on[j] = j != i;
      }
#pragma omp simd reduction(+ : fx, fy, l, v)
      for (int j = 0; j < N; j++) {
        const double s_ = sxi * cx[j] - cxi * sx[j], c_ = cxi * cx[j] + sxi * sx[j], u_ = syi * cy[j] - cyi * sy[j],
                     d_ = cyi * cy[j] + syi * sy[j], vx = 1 - c_, vy = 1 - d_, qx = 1 + vx / 3 + 2 * vx * vx / 15,
                     qy = 1 + vy / 3 + 2 * vy * vy / 15, wx = 1. / 3 + 4 * vx / 15, wy = 1. / 3 + 4 * vy / 15;
        snx[j] = s_;
        csx[j] = c_;
        sny[j] = u_;
        csy[j] = d_;
        ax[j] = s_ * qx * ik;
        ay[j] = u_ * qy * ik;
        bx[j] = c_ * qx + s_ * s_ * wx;
        by[j] = d_ * qy + u_ * u_ * wy;
        ta[j] = (vx * (1 + vx / 6 + 2 * vx * vx / 45) + vy * (1 + vy / 6 + 2 * vy * vy / 45)) * ik2;
        a2[j] = ax[j] * ax[j] + ay[j] * ay[j];
        zx[j] = k * s_ * (-qx + 3 * c_ * wx + s_ * s_ * (4. / 15));
        zy[j] = k * u_ * (-qy + 3 * d_ * wy + u_ * u_ * (4. / 15));
        const double r2 = 2 * ta[j] + 1 - on[j], r = std::sqrt(r2),
                     ex = on[j] * rs * (1 - lk[j] * (2. / 3)) * std::exp(-r2), c1 = ex * (1 - 2 * r2) / r,
                     c2 = ex * r * (-6 + 4 * r2);
        fx += c1 * ax[j];
        fy += c1 * ay[j];
        l += (c2 - c1) * a2[j] / r2 + c1 * (bx[j] + by[j]);
        v += on[j] / r;
      }
      for (int w = 0; w < 7; w++) {
        const double bw = b[w], u0 = u[0][w], u1 = u[1][w], h0 = h[0][w], h1_ = h[1][w];
        double *keep = Q && w >= 1 && w <= 4 ? Q->e[w - 1][i] : nullptr;
        alignas(64) double e[N];
#pragma omp simd
        for (int j = 0; j < N; j++) {
          e[j] = on[j] * std::exp(bw * ta[j]);
          const double uu = e[j] * bw * (lk[j] * u0 + (1 - lk[j]) * u1), hh = e[j] * (lk[j] * h0 + (1 - lk[j]) * h1_);
          f1[j] += uu;
          f2[j] += uu * bw;
          e0[j] += hh;
          e1[j] += hh * bw;
          e2[j] += hh * bw * bw;
        }
        if (keep) std::copy(e, e + N, keep);
      }
      if (rippled) {
        alignas(64) double v0[N] = {}, v1[N] = {}, v2[N] = {};
        for (int n = 12; n >= 0; n--)
#pragma omp simd
          for (int j = 0; j < N; j++) {
            const double q = -2 * br * ta[j];
            v2[j] = v2[j] * q + v1[j];
            v1[j] = v1[j] * q + v0[j];
            v0[j] = v0[j] * q + lk[j] * rp[0][n] + (1 - lk[j]) * rp[1][n];
          }
#pragma omp simd
        for (int j = 0; j < N; j++) {
          const double e = on[j] * br * std::exp(br * ta[j]);
          f1[j] += e * (v0[j] - 2 * v1[j]);
          f2[j] += e * br * (v0[j] - 4 * v1[j] + 8 * v2[j]);
        }
      }
#pragma omp simd reduction(+ : fx, fy, l, mx, my, lx, lyy)
      for (int j = 0; j < N; j++) {
        const double fw = on[j] * (lk[j] * fl[0] - (1 - lk[j]) * fl[0] + fl[1]),
                     lh = e1[j] * (bx[j] + by[j]) + e2[j] * a2[j];
        h1[i][j] = e1[j];
        ZX[i][j] = e0[j] * bx[j] + k2 * csx[j] * fw;
        ZY[i][j] = e0[j] * by[j] + k2 * csy[j] * fw;
        fx += f1[j] * ax[j];
        fy += f1[j] * ay[j];
        l += f1[j] * (bx[j] + by[j]) + f2[j] * a2[j];
        mx += e0[j] * ax[j] + k * snx[j] * fw;
        my += e0[j] * ay[j] + k * sny[j] * fw;
        lx += ax[j] * lh + e0[j] * zx[j] + 2 * e1[j] * ax[j] * bx[j] - k3 * snx[j] * fw;
        lyy += ay[j] * lh + e0[j] * zy[j] + 2 * e1[j] * ay[j] * by[j] - k3 * sny[j] * fw;
      }
      if (Q) {
        std::copy(ax, ax + N, Q->X[i]);
        std::copy(ay, ay + N, Q->Y[i]);
        std::copy(bx, bx + N, Q->x1[i]);
        std::copy(by, by + N, Q->y1[i]);
        std::copy(zx, zx + N, Q->x2[i]);
        std::copy(zy, zy + N, Q->y2[i]);
        std::copy(a2, a2 + N, Q->ss[i]);
        for (int j = 0; j < N; j++) Q->lt[i][j] = bx[j] + by[j];
      }
      F[2 * i] = fx;
      F[2 * i + 1] = fy;
      lap += l;
      V += .5 * v;
      y[2 * i] = xi + mx;
      y[2 * i + 1] = yi + my;
      LY[2 * i] = 2 * lx;
      LY[2 * i + 1] = 2 * lyy;
    }
    for (int q = 0; q < nsh; q++) {
      const int m = int(sh[3 * q + 2]);
      const double qx = k * sh[3 * q], qy = k * sh[3 * q + 1];
      alignas(64) double c[N], s[N];
      double a = 0, d = 0, as = 0, ds = 0;
      W.wave(int(sh[3 * q]), int(sh[3 * q + 1]), c, s);
      for (int i = 0; i < N; i++) {
        const double z = i < U ? 1 : -1;
        a += c[i];
        d += s[i];
        as += z * c[i];
        ds += z * s[i];
      }
      for (int i = 0; i < N; i++) {
        const double z = i < U ? 1 : -1, t = 2 * (p[m] * (d * c[i] - a * s[i]) + ps[m] * z * (ds * c[i] - as * s[i]));
        F[2 * i] += t * qx;
        F[2 * i + 1] += t * qy;
      }
      lap += 2 * (qx * qx + qy * qy) * (p[m] * (N - a * a - d * d) + ps[m] * (N - as * as - ds * ds));
    }
    if (Q) field(*Q, W, F, lap);
    for (int q = 0; q < nv; q++) {
      double a, d;
      W.sums(int(pot[3 * q]), int(pot[3 * q + 1]), a, d);
      V += .5 * pot[3 * q + 2] * (a * a + d * d);
    }
    // determinant of the moved positions
    static thread_local vector<double> c, s;
    c.resize(N * norb);
    s.resize(N * norb);
#pragma omp simd
    for (int i = 0; i < N; i++) {
      sx[i] = std::sin(k * y[2 * i]);
      cx[i] = std::cos(k * y[2 * i]);
      sy[i] = std::sin(k * y[2 * i + 1]);
      cy[i] = std::cos(k * y[2 * i + 1]);
    }
    W.fill(sx, cx, sy, cy);
    for (int q = 0; q < norb; q++) {
      alignas(64) double u[N], v[N];
      W.wave(int(std::lround(orb[3 * q] / k)), int(std::lround(orb[3 * q + 1] / k)), u, v);
      for (int i = 0; i < N; i++) {
        c[i * norb + q] = u[i];
        s[i * norb + q] = v[i];
      }
    }
    std::fill(Gy, Gy + H, 0.);
    static thread_local vector<double> Hy;
    if (!PAIR) {
      if (complete) Hy.assign(H * H, 0.);
      for (int t = 0; t < 2; t++) block(G, c.data(), s.data(), t * U, t ? N - U : U, Gy, complete ? Hy.data() : 0);
    } else {
      for (int i = 0; i < U; i++)
        for (int j = 0; j < U; j++) {
          double t = 0;
          const double *a = &c[i * norb], *d = &s[i * norb], *e = &c[(U + j) * norb], *f = &s[(U + j) * norb];
          for (int q = 0; q < norb; q++) t += orb[3 * q + 2] * (a[q] * e[q] + d[q] * f[q]);
          M[i * U + j] = t;
        }
      double ld, sg;
      G.inverse(M, Bi, ld, sg);  // Bi M = 1
      vector<double> C1(norb), S1(norb);
      for (int i = 0; i < U; i++) {
        std::fill(C1.begin(), C1.end(), 0.);
        std::fill(S1.begin(), S1.end(), 0.);
        for (int j = 0; j < U; j++) {
          const double z = Bi[j * U + i];
          for (int q = 0; q < norb; q++) {
            C1[q] += z * c[(U + j) * norb + q];
            S1[q] += z * s[(U + j) * norb + q];
          }
        }
        for (int q = 0; q < norb; q++) {
          const double t = -(s[i * norb + q] * C1[q] - c[i * norb + q] * S1[q]) * orb[3 * q + 2];
          Gy[2 * i] += t * orb[3 * q];
          Gy[2 * i + 1] += t * orb[3 * q + 1];
        }
      }
      for (int j = 0; j < U; j++) {
        std::fill(C1.begin(), C1.end(), 0.);
        std::fill(S1.begin(), S1.end(), 0.);
        for (int i = 0; i < U; i++) {
          const double z = Bi[j * U + i];
          for (int q = 0; q < norb; q++) {
            C1[q] += z * c[i * norb + q];
            S1[q] += z * s[i * norb + q];
          }
        }
        const int m = U + j;
        for (int q = 0; q < norb; q++) {
          const double t = -(s[m * norb + q] * C1[q] - c[m * norb + q] * S1[q]) * orb[3 * q + 2];
          Gy[2 * m] += t * orb[3 * q];
          Gy[2 * m + 1] += t * orb[3 * q + 1];
        }
      }
    }
    double f2 = 0, fg = 0, gg = 0, g4 = 0;
    g2 = 0;
    for (int i = 0; i < N; i++) {
      double gx = Gy[2 * i], gy = Gy[2 * i + 1];
      const double ax = gx, ay = gy;
#pragma omp simd reduction(+ : gx, gy)
      for (int j = 0; j < N; j++) {
        const double dx = ax - Gy[2 * j], dy = ay - Gy[2 * j + 1], t = h1[i][j] * (dx * SX[i][j] + dy * SY[i][j]);
        gx += dx * ZX[i][j] + t * SX[i][j];
        gy += dy * ZY[i][j] + t * SY[i][j];
      }
      const double fx = F[2 * i], fy = F[2 * i + 1];
      f2 += fx * fx + fy * fy;
      fg += fx * gx + fy * gy;
      gg += gx * gx + gy * gy;
      g4 += sq(gx * gx + gy * gy);
      gd[2 * i] = gx;
      gd[2 * i + 1] = gy;
      g[2 * i] = fx + gx;
      g[2 * i + 1] = fy + gy;
      g2 += sq(g[2 * i]) + sq(g[2 * i + 1]);
    }
    gd2 = gg;
    near = std::sqrt(g4);
    const double B = 1e6 / N / rs * (V + v0) - K * (lap + f2 + 2 * fg);
    if (!complete) return B;
    double ld2 = gg;
    for (int i = 0; i < H; i++) ld2 += Gy[i] * LY[i];
    // J = dy/dx, stored by columns of x: Jt[c][r] = dy_r / dx_c;  Hy = second derivatives of log|D| with respect to y
    static thread_local vector<double> Jt, P, Mg, Mh, MB, BM, MBM;
    Jt.assign(H * H, 0.);
    if (PAIR) Hy.assign(H * H, 0.);
    P.assign(H, 0.);
    const int u2 = U * U;
    Mg.assign(2 * u2, 0.);
    Mh.assign(3 * u2, 0.);
    MB.assign(2 * u2, 0.);
    BM.assign(2 * u2, 0.);
    MBM.assign(4 * u2, 0.);
    for (int i = 0; i < N; i++) {
      double d[4] = {1, 0, 0, 1};
      for (int j = 0; j < N; j++)
        if (j != i) {
          const double t = h1[i][j], a = t * SX[i][j] * SX[i][j] + ZX[i][j], b_ = t * SX[i][j] * SY[i][j],
                       c_ = t * SY[i][j] * SY[i][j] + ZY[i][j];
          d[0] += a;
          d[1] += b_;
          d[2] += b_;
          d[3] += c_;  // dy_i / dx_j = - that matrix
          Jt[(2 * j) * H + 2 * i] = -a;
          Jt[(2 * j) * H + 2 * i + 1] = -b_;
          Jt[(2 * j + 1) * H + 2 * i] = -b_;
          Jt[(2 * j + 1) * H + 2 * i + 1] = -c_;
        }
      Jt[(2 * i) * H + 2 * i] = d[0];
      Jt[(2 * i) * H + 2 * i + 1] = d[1];
      Jt[(2 * i + 1) * H + 2 * i] = d[2];
      Jt[(2 * i + 1) * H + 2 * i + 1] = d[3];
    }
    if (PAIR) {
      for (int i = 0; i < U; i++)
        for (int j = 0; j < U; j++) {
          double a = 0, b_ = 0, h0 = 0, h1_ = 0, h2_ = 0;
          const double *ci = &c[i * norb], *si = &s[i * norb], *cj = &c[(U + j) * norb], *sj = &s[(U + j) * norb];
          for (int q = 0; q < norb; q++) {
            const double w = orb[3 * q + 2], ox = orb[3 * q], oy = orb[3 * q + 1],
                         sn = w * (si[q] * cj[q] - ci[q] * sj[q]), cs = w * (ci[q] * cj[q] + si[q] * sj[q]);
            a -= ox * sn;
            b_ -= oy * sn;
            h0 -= ox * ox * cs;
            h1_ -= ox * oy * cs;
            h2_ -= oy * oy * cs;
          }
          Mg[i * U + j] = a;
          Mg[u2 + i * U + j] = b_;
          Mh[i * U + j] = h0;
          Mh[u2 + i * U + j] = h1_;
          Mh[2 * u2 + i * U + j] = h2_;
        }
      auto mul = [&](const double *A, const double *C_, double *R) {
        for (int i = 0; i < U; i++)
          for (int q = 0; q < U; q++) {
            const double z = A[i * U + q];
#pragma omp simd
            for (int j = 0; j < U; j++) R[i * U + j] += z * C_[q * U + j];
          }
      };
      for (int a = 0; a < 2; a++) {
        mul(&Mg[a * u2], &Bi[0], &MB[a * u2]);
        mul(&Bi[0], &Mg[a * u2], &BM[a * u2]);
      }
      for (int a = 0; a < 2; a++)
        for (int b_ = 0; b_ < 2; b_++) mul(&MB[a * u2], &Mg[b_ * u2], &MBM[(2 * a + b_) * u2]);
      for (int a = 0; a < 2; a++)
        for (int b_ = 0; b_ < 2; b_++) {
          const double *h = &Mh[(a + b_) * u2];
          for (int i = 0; i < U; i++) {
            double t = 0;
            for (int j = 0; j < U; j++) t += Bi[j * U + i] * h[i * U + j];
            Hy[(2 * i + a) * H + 2 * i + b_] += t;
            for (int q = 0; q < U; q++)
              Hy[(2 * i + a) * H + 2 * q + b_] -= MB[a * u2 + i * U + q] * MB[b_ * u2 + q * U + i];
          }
          for (int j = 0; j < U; j++) {
            const int m = U + j;
            double t = 0;
            for (int i = 0; i < U; i++) t += Bi[j * U + i] * h[i * U + j];
            Hy[(2 * m + a) * H + 2 * m + b_] += t;
            for (int l = 0; l < U; l++)
              Hy[(2 * m + a) * H + 2 * (U + l) + b_] -= BM[b_ * u2 + j * U + l] * BM[a * u2 + l * U + j];
          }
          for (int i = 0; i < U; i++)
            for (int j = 0; j < U; j++) {
              const double z = Bi[j * U + i] * (MBM[(2 * a + b_) * u2 + i * U + j] - h[i * U + j]);
              Hy[(2 * i + a) * H + 2 * (U + j) + b_] = z;
              Hy[(2 * (U + j) + b_) * H + 2 * i + a] = z;
            }
        }
    }
    for (int r = 0; r < H; r++) {
      double *p = &P[0];
      const double *j = &Jt[r * H];
      std::fill(p, p + H, 0.);
      for (int q = 0; q < H; q++) {
        const double z = j[q], *h = &Hy[q * H];
#pragma omp simd
        for (int m = 0; m < H; m++) p[m] += z * h[m];
      }
      for (int m = 0; m < H; m++) ld2 += p[m] * j[m];
    }
    nodal = -K * (ld2 + 2 * fg);
    return B - K * ld2;
  }
};
// tw = [n, dt, w, m, c, t_0 .. t_{n-1}] as in clock.h; tw[5 ...] all zero but the last gives the midpoint form
struct CheapClock {
  Cheap C;
  bool complete;
  int n;
  double dt, w, m, c, c2, t[16];
  CheapClock(const double *par, const double *a, bool full)
      : C(par), complete(full), n(int(a[0])), dt(a[1]), w(a[2]), m(a[3]), c(a[4]) {
    std::copy(a + 5, a + 5 + n, t);
    c2 = w < 0 ? a[5 + n] : c;
  }
  double chi(const Gas &G, const double *x) const {
    double y[H], d[H], g2, s = 0;
    std::copy(x, x + H, y);
    for (int q = 0;; q++) {
      const double B = C(G, y, d, g2, complete && t[q]);
      s -= t[q] * shape(B - m, g2, w, c);
      if (q == n - 1) return s;
      move(C.K, dt, w, c2, d, g2, y);
    }
  }
};
extern "C" {
// one pass per configuration: energy (B or E), |grad log phi|^2, |grad log|D||^2 and grad log phi
void cheap_pass(double rs, const double *b, const double *f, const double *c, int nc, int kind, const double *par,
                int complete, int m, const double *x, double *out, double *g) {
#pragma omp parallel
  {
    Gas G(rs, b, f, c, nc, kind);
    Cheap C(par);
#pragma omp for schedule(static)
    for (int s = 0; s < m; s++) {
      double *o = out + 4 * (long)s;
      o[0] = C(G, x + (long)s * H, g + (long)s * H, o[1], complete);
      o[2] = C.gd2;
      o[3] = C.near;
    }
  }
}
void cheap_eval(double rs, const double *b, const double *f, const double *c, int nc, int kind, const double *par,
                const double *tw, int complete, int m, const double *x, double *out, double *g) {
#pragma omp parallel
  {
    Gas G(rs, b, f, c, nc, kind);
    CheapClock Q(par, tw, complete);
#pragma omp for schedule(static)
    for (int s = 0; s < m; s++) {
      double g2;
      out[3 * s] = Q.C(G, x + (long)s * H, g + (long)s * H, g2, complete);
      out[3 * s + 1] = g2;
      out[3 * s + 2] = Q.chi(G, x + (long)s * H);
    }
  }
}
void cheap_svmc(double rs, const double *b, const double *f, const double *c, int nc, int kind, const double *par,
                const double *tw, int complete, int chains, long seed, int burn, int count, int thin, int sub,
                double step, double *x, double *xs, double *acc) {
#pragma omp parallel for schedule(dynamic, 1)
  for (int ch = 0; ch < chains; ch++) {
    Gas G(rs, b, f, c, nc, kind);
    CheapClock Q(par, tw, complete);
    surrogate(
        G, [&](const double *q) { return Q.chi(G, q); }, seed + 7919L * ch, burn, count, thin, sub, step, x + ch * H,
        xs + (long)ch * count * H, acc + 2 * ch);
  }
}
}
