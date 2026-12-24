// The value of a smooth state (c[40] = 1, plane-wave pairing determinant) written for vector units: same number as
// Gas::eval<double>, about four times faster.
struct Fast {
  const Gas &G;
  double k, L;
  vector<int> oa, ob;
  vector<double> ow;
  int sa[64], sb[64], sm[64], ns;
  bool ok;
  alignas(64) double like[N][N], on[N][N];
  explicit Fast(const Gas &g) : G(g), k(g.k), L(g.L), ns(0) {
    ok = g.soft && g.kind == 1;
    for (int i = 2; i < 14; i++)
      if (g.c[i]) ok = false;
    for (int i = 0; i < N; i++)
      for (int j = 0; j < N; j++) {
        on[i][j] = i != j;
        like[i][j] = (i < U) == (j < U);
      }
    int idx = -1, last = 0;
    for (int q = 0; q < g.nw13; q++) {
      if (g.w[q].m != last) {
        last = g.w[q].m;
        idx++;
      }
      sa[ns] = g.w[q].a;
      sb[ns] = g.w[q].b;
      sm[ns++] = idx;
    }
    oa = {0};
    ob = {0};
    ow = {1.};
    idx = -1;
    last = 0;
    for (size_t a = 0; a < g.w.size(); a++) {
      double v = 2;
      if ((int)a >= U / 2) {
        if (g.w[a].m != last) {
          idx++;
          last = g.w[a].m;
        }
        if (idx >= 3) break;
        if (!g.c[14 + idx]) continue;
        v = 2 * g.c[14 + idx];
      }
      oa.push_back(g.w[a].a);
      ob.push_back(g.w[a].b);
      ow.push_back(v);
    }
  }
  // cos and sin of n k x for n = 0 .. m
  static void powers(const double *c1, const double *s1, int m, double c[][N], double s[][N]) {
    for (int i = 0; i < N; i++) {
      c[0][i] = 1;
      s[0][i] = 0;
    }
    for (int n = 1; n <= m; n++)
      for (int i = 0; i < N; i++) {
        c[n][i] = c[n - 1][i] * c1[i] - s[n - 1][i] * s1[i];
        s[n][i] = s[n - 1][i] * c1[i] + c[n - 1][i] * s1[i];
      }
  }
  double value(const double *x, double &sg) const {
    if (!ok) return G.eval<double>(x, sg);
    static const double be[7] = {-1 / sq(.34),  -1 / sq(.48), -1 / sq(.68), -1 / sq(.95),
                                 -1 / sq(1.35), -1 / sq(1.9), -1 / sq(2.7)};
    alignas(64) double px[N], py[N], sx[N], cx[N], sy[N], cy[N], yx[N], yy[N], X[N], Y[N], t[N], T1[N], T2[N], ss[N],
        E[7][N], C[12][N], S[12][N], D[12][N], F_[12][N];
    for (int i = 0; i < N; i++) {
      px[i] = x[2 * i];
      py[i] = x[2 * i + 1];
    }
#pragma omp simd
    for (int i = 0; i < N; i++) {
      sx[i] = std::sin(k * px[i]);
      cx[i] = std::cos(k * px[i]);
      sy[i] = std::sin(k * py[i]);
      cy[i] = std::cos(k * py[i]);
    }
    const double ik = 1 / k, ik2 = ik * ik, iL = 1 / L, f0 = G.c[18] + G.c[17], f1 = G.c[18] - G.c[17];
    double J = 0, a = 0;
    for (int i = 0; i < N; i++) {
      const double xi = px[i], yi = py[i], sxi = sx[i], cxi = cx[i], syi = sy[i], cyi = cy[i];
      const double *lk = like[i], *o = on[i];
      double A = 0, mx = 0, my = 0;
#pragma omp simd reduction(+ : A, mx, my)
      for (int j = 0; j < N; j++) {
        const double snx = sxi * cx[j] - cxi * sx[j], csx = cxi * cx[j] + sxi * sx[j], sny = syi * cy[j] - cyi * sy[j],
                     csy = cyi * cy[j] + syi * sy[j], vx = 1 - csx, vy = 1 - csy;
        X[j] = snx * (1 + vx / 3 + 2 * vx * vx / 15) * ik;
        Y[j] = sny * (1 + vy / 3 + 2 * vy * vy / 15) * ik;
        t[j] = (vx * (1 + vx / 6 + 2 * vx * vx / 45) + vy * (1 + vy / 6 + 2 * vy * vy / 45)) * ik2;
        A += (lk[j] * (1. / 3) + 1 - lk[j]) * G.rs * std::sqrt(2 * o[j] * t[j]) * std::exp(-2 * t[j]);
        const double x2 = X[j] * X[j], y2 = Y[j] * Y[j], fw = k * (lk[j] * f0 + (1 - lk[j]) * f1);
        ss[j] = x2 + y2;
        T1[j] = .5 * (x2 - y2);
        T2[j] = X[j] * Y[j];
        mx += fw * snx;
        my += fw * sny;
      }
      for (int q = 0; q < 7; q++) {
        const double b = be[q], u0 = G.pu[0][q], u1 = G.pu[1][q], h0 = G.ph_[0][q], h1 = G.ph_[1][q];
        double *e = E[q];
#pragma omp simd reduction(+ : A, mx, my)
        for (int j = 0; j < N; j++) {
          e[j] = o[j] * std::exp(b * t[j]);
          const double h = e[j] * (lk[j] * h0 + (1 - lk[j]) * h1);
          A += e[j] * (lk[j] * u0 + (1 - lk[j]) * u1);
          mx += h * X[j];
          my += h * Y[j];
        }
      }
      if (G.rippled) {
        const double b = -1 / sq(.75);
        alignas(64) double v[N] = {};
        for (int n = 12; n >= 0; n--)
#pragma omp simd
          for (int j = 0; j < N; j++) v[j] = v[j] * (-2 * b * t[j]) + lk[j] * G.pr[0][n] + (1 - lk[j]) * G.pr[1][n];
#pragma omp simd reduction(+ : A)
        for (int j = 0; j < N; j++) A += o[j] * v[j] * std::exp(b * t[j]);
      }
      J += .5 * A;
      yx[i] = xi + mx;
      yy[i] = yi + my;
      for (int l = 0; l < 4; l++) {
        const double *q = G.field + 8 * l, *e = E[l + 1];
        double z[8] = {}, p = 0, z0 = 0, z1 = 0, z2 = 0, z3 = 0, z4 = 0, z5 = 0, z6 = 0, z7 = 0;
#pragma omp simd reduction(+ : p, z0, z1, z2, z3, z4, z5, z6, z7)
        for (int j = 0; j < N; j++) {
          const double g = e[j], u = g * lk[j], v = g - u, g2 = g * g * ss[j], m = 1 - lk[j];
          p += g * (lk[j] * q[0] + m * q[1]) - 2 * g2 * (lk[j] * q[2] + m * q[3]) -
               g2 * ss[j] * (lk[j] * q[5] + m * q[6]);
          z0 += u * X[j];
          z1 += v * X[j];
          z2 += u * Y[j];
          z3 += v * Y[j];
          z4 += u * T1[j];
          z5 += v * T1[j];
          z6 += u * T2[j];
          z7 += v * T2[j];
        }
        z[0] = z0;
        z[1] = z1;
        z[2] = z2;
        z[3] = z3;
        z[4] = z4;
        z[5] = z5;
        z[6] = z6;
        z[7] = z7;
        a += .5 * p;
        for (int d = 0; d < 4; d++) {
          const double *w = q + (d < 2 ? 2 : 5), m = d < 2 ? 1 : 2, A_ = z[2 * d], B_ = z[2 * d + 1];
          a += m * (w[0] * A_ * A_ + w[1] * B_ * B_ + 2 * w[2] * A_ * B_);
        }
      }
    }
    a += G.field[40];
    powers(cx, sx, 3, C, S);
    powers(cy, sy, 3, D, F_);
    for (int q = 0; q < ns; q++) {
      const int n = sa[q], b = std::abs(sb[q]);
      const double g = sb[q] < 0 ? -1 : 1;
      double c = 0, s = 0, cs = 0, sd = 0;
#pragma omp simd reduction(+ : c, s, cs, sd)
      for (int i = 0; i < N; i++) {
        const double u = C[n][i] * D[b][i] - g * S[n][i] * F_[b][i], v = S[n][i] * D[b][i] + g * C[n][i] * F_[b][i],
                     z = i < U ? 1 : -1;
        c += u;
        s += v;
        cs += z * u;
        sd += z * v;
      }
      const double h = c * c + s * s - N;
      a += G.field[32 + sm[q]] * h;
      J += G.p[sm[q]] * h + G.ps[sm[q]] * (cs * cs + sd * sd - N);
    }
    J += Gas::cap(a);
#pragma omp simd
    for (int i = 0; i < N; i++) {
      sx[i] = std::sin(k * yx[i]);
      cx[i] = std::cos(k * yx[i]);
      sy[i] = std::sin(k * yy[i]);
      cy[i] = std::cos(k * yy[i]);
    }
    int m = 0;
    for (size_t q = 0; q < oa.size(); q++) m = std::max(m, std::max(oa[q], std::abs(ob[q])));
    powers(cx, sx, m, C, S);
    powers(cy, sy, m, D, F_);
    static thread_local vector<double> M;
    if (!PAIR) {
      double all = J;
      sg = 1;
      for (int s = 0; s < 2; s++) {
        const int n = s ? N - U : U;
        if (!n) continue;
        M.assign(n * n, 1.);
        for (int q = 1; q <= (n - 1) / 2; q++) {
          const double *c1 = C[oa[q]] + s * U, *s1 = S[oa[q]] + s * U, *c2 = D[std::abs(ob[q])] + s * U,
                       *s2 = F_[std::abs(ob[q])] + s * U, g = ob[q] < 0 ? -1 : 1;
          for (int i = 0; i < n; i++) {
            M[i * n + 2 * q - 1] = c1[i] * c2[i] - g * s1[i] * s2[i];
            M[i * n + 2 * q] = s1[i] * c2[i] + g * c1[i] * s2[i];
          }
        }
        double l, t;
        G.logdet(M, l, t, n);
        all += l;
        sg *= t;
      }
      return all;
    }
    M.assign(U * U, 0.);
    for (size_t q = 0; q < oa.size(); q++) {
      alignas(64) double u[N], v[N];
      const int n = oa[q], b = std::abs(ob[q]);
      const double g = ob[q] < 0 ? -1 : 1;
#pragma omp simd
      for (int i = 0; i < N; i++) {
        u[i] = C[n][i] * D[b][i] - g * S[n][i] * F_[b][i];
        v[i] = S[n][i] * D[b][i] + g * C[n][i] * F_[b][i];
      }
      for (int i = 0; i < U; i++) {
        const double p = ow[q] * u[i], r = ow[q] * v[i];
        double *R = &M[i * U];
#pragma omp simd
        for (int j = 0; j < U; j++) R[j] += p * u[U + j] + r * v[U + j];
      }
    }
    double ld;
    G.logdet(M, ld, sg);
    return J + ld - (U - 1) * std::log(2.);
  }
};
