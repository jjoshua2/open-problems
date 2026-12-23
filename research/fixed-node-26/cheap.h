// Cheap form of the factor (see cheap.py): force, |force|^2 and B = V - K (lap U + |grad U|^2 + 2 grad U . grad log|D|) of phi = e^U D in one pass over the pairs.
// par: [L, k, rs, nsh, norb, nv, v0, u[7][2], h[7][2], p[4], ps[4], flow[2], b[7]] then nsh x (a, b, shell), norb x (qx, qy, weight), nv x (a, b, c).
struct Cheap {
  double L, k, rs, v0, u[2][7], h[2][7], p[4], ps[4], fl[2], b[7], K; int nsh, norb, nv; const double *sh, *orb, *pot;
  mutable vector<double> M, Bi;
  Cheap(const double *a) {
    L = a[0]; k = a[1]; rs = a[2]; nsh = int(a[3]); norb = int(a[4]); nv = int(a[5]); v0 = a[6]; a += 7; K = 5e5 / N / (rs * rs);
    for (int w = 0; w < 7; w++) for (int s = 0; s < 2; s++) { u[s][w] = a[2 * w + s]; h[s][w] = a[14 + 2 * w + s]; } a += 28;
    std::copy(a, a + 4, p); std::copy(a + 4, a + 8, ps); fl[0] = a[8]; fl[1] = a[9]; std::copy(a + 10, a + 17, b); a += 17; sh = a; orb = sh + 3 * nsh; pot = orb + 3 * norb; M.resize(U * U); Bi.resize(U * U);
  }
  // returns B; g = grad log phi, g2 = |g|^2
  double operator()(const Gas &G, const double *x, double *g, double &g2) const {
    alignas(64) double sx[N], sy[N], cx[N], cy[N], X[N], Y[N], s1x[N], s1y[N], tau[N], lt[N], ss[N], h0[N][N], h1[N][N], SX[N][N], SY[N][N], TX[N][N], TY[N][N], CX[N][N], CY[N][N], ZX[N][N], ZY[N][N], y[H], F[H], Gy[H];
    for (int i = 0; i < N; i++) { sx[i] = std::sin(k * x[2 * i]); cx[i] = std::cos(k * x[2 * i]); sy[i] = std::sin(k * x[2 * i + 1]); cy[i] = std::cos(k * x[2 * i + 1]); }
    double lap = 0, V = 0; const double ik = 1 / k, ik2 = ik * ik;
    for (int i = 0; i < N; i++) {
      double fx = 0, fy = 0, l = 0, mx = 0, my = 0, v = 0; const double xi = x[2 * i], yi = x[2 * i + 1];
      #pragma omp simd reduction(+:fx,fy,l,mx,my,v)
      for (int j = 0; j < N; j++) {
        const double on = j != i, like = (i < U) == (j < U);
        const double snx = sx[i] * cx[j] - cx[i] * sx[j], csx = cx[i] * cx[j] + sx[i] * sx[j], sny = sy[i] * cy[j] - cy[i] * sy[j], csy = cy[i] * cy[j] + sy[i] * sy[j], vx = 1 - csx, vy = 1 - csy;
        const double qx = 1 + vx / 3 + 2 * vx * vx / 15, qy = 1 + vy / 3 + 2 * vy * vy / 15, wx = 1. / 3 + 4 * vx / 15, wy = 1. / 3 + 4 * vy / 15;
        const double ax = snx * qx * ik, ay = sny * qy * ik, bx = csx * qx + snx * snx * wx, by = csy * qy + sny * sny * wy, t = (vx * (1 + vx / 6 + 2 * vx * vx / 45) + vy * (1 + vy / 6 + 2 * vy * vy / 45)) * ik2, a2 = ax * ax + ay * ay;
        double f1 = 0, f2 = 0, e0 = 0, e1 = 0;
        for (int w = 0; w < 7; w++) { const double e = std::exp(b[w] * t), uu = like ? u[0][w] : u[1][w], hh = like ? h[0][w] : h[1][w]; f1 += uu * b[w] * e; f2 += uu * b[w] * b[w] * e; e0 += hh * e; e1 += hh * b[w] * e; }
        double dx = xi - x[2 * j], dy = yi - x[2 * j + 1]; dx -= L * std::nearbyint(dx / L); dy -= L * std::nearbyint(dy / L);
        const double r2 = dx * dx + dy * dy + 1 - on, r = std::sqrt(r2), ex = (like ? rs / 3 : rs) * std::exp(-r2), c1 = ex * (1 - 2 * r2) / r, c2 = ex * r * (-6 + 4 * r2), fw = (like ? fl[0] : -fl[0]) + fl[1];
        fx += on * (f1 * ax + c1 * dx); fy += on * (f1 * ay + c1 * dy); l += on * (f1 * (bx + by) + f2 * a2 + c2 + c1); v += on / std::sqrt(2 * t + 1 - on);
        SX[i][j] = ax; SY[i][j] = ay; h1[i][j] = on * e1; ZX[i][j] = on * (e0 * bx + k * k * csx * fw); ZY[i][j] = on * (e0 * by + k * k * csy * fw); mx += on * (e0 * ax + k * snx * fw); my += on * (e0 * ay + k * sny * fw);
      }
      F[2 * i] = fx; F[2 * i + 1] = fy; lap += l; V += .5 * v; y[2 * i] = xi + mx; y[2 * i + 1] = yi + my;
    }
    for (int q = 0; q < nsh; q++) {
      const int m = int(sh[3 * q + 2]); if (m >= 4) continue; const double qx = k * sh[3 * q], qy = k * sh[3 * q + 1]; double c[N], s[N], a = 0, d = 0, as = 0, ds = 0;
      for (int i = 0; i < N; i++) { const double t = qx * x[2 * i] + qy * x[2 * i + 1], z = i < U ? 1 : -1; c[i] = std::cos(t); s[i] = std::sin(t); a += c[i]; d += s[i]; as += z * c[i]; ds += z * s[i]; }
      for (int i = 0; i < N; i++) { const double z = i < U ? 1 : -1, t = 2 * (p[m] * (d * c[i] - a * s[i]) + ps[m] * z * (ds * c[i] - as * s[i])); F[2 * i] += t * qx; F[2 * i + 1] += t * qy; }
      lap += 2 * (qx * qx + qy * qy) * (p[m] * (N - a * a - d * d) + ps[m] * (N - as * as - ds * ds));
    }
    for (int q = 0; q < nv; q++) { const double qx = k * pot[3 * q], qy = k * pot[3 * q + 1]; double a = 0, d = 0; for (int i = 0; i < N; i++) { const double t = qx * x[2 * i] + qy * x[2 * i + 1]; a += std::cos(t); d += std::sin(t); } V += .5 * pot[3 * q + 2] * (a * a + d * d); }
    // determinant of the moved positions
    vector<double> c(N * norb), s(N * norb); for (int i = 0; i < N; i++) for (int q = 0; q < norb; q++) { const double t = orb[3 * q] * y[2 * i] + orb[3 * q + 1] * y[2 * i + 1]; c[i * norb + q] = std::cos(t); s[i * norb + q] = std::sin(t); }
    for (int i = 0; i < U; i++) for (int j = 0; j < U; j++) { double t = 0; const double *a = &c[i * norb], *d = &s[i * norb], *e = &c[(U + j) * norb], *f = &s[(U + j) * norb]; for (int q = 0; q < norb; q++) t += orb[3 * q + 2] * (a[q] * e[q] + d[q] * f[q]); M[i * U + j] = t; }
    double ld, sg; G.inverse(M, Bi, ld, sg);   // Bi M = 1
    std::fill(Gy, Gy + H, 0.); vector<double> C1(norb), S1(norb);
    for (int i = 0; i < U; i++) { std::fill(C1.begin(), C1.end(), 0.); std::fill(S1.begin(), S1.end(), 0.); for (int j = 0; j < U; j++) { const double z = Bi[j * U + i]; for (int q = 0; q < norb; q++) { C1[q] += z * c[(U + j) * norb + q]; S1[q] += z * s[(U + j) * norb + q]; } }
      for (int q = 0; q < norb; q++) { const double t = -(s[i * norb + q] * C1[q] - c[i * norb + q] * S1[q]) * orb[3 * q + 2]; Gy[2 * i] += t * orb[3 * q]; Gy[2 * i + 1] += t * orb[3 * q + 1]; } }
    for (int j = 0; j < U; j++) { std::fill(C1.begin(), C1.end(), 0.); std::fill(S1.begin(), S1.end(), 0.); for (int i = 0; i < U; i++) { const double z = Bi[j * U + i]; for (int q = 0; q < norb; q++) { C1[q] += z * c[i * norb + q]; S1[q] += z * s[i * norb + q]; } } const int m = U + j;
      for (int q = 0; q < norb; q++) { const double t = -(s[m * norb + q] * C1[q] - c[m * norb + q] * S1[q]) * orb[3 * q + 2]; Gy[2 * m] += t * orb[3 * q]; Gy[2 * m + 1] += t * orb[3 * q + 1]; } }
    double f2 = 0, fg = 0; g2 = 0;
    for (int i = 0; i < N; i++) { double gx = Gy[2 * i], gy = Gy[2 * i + 1]; const double ax = gx, ay = gy;
      #pragma omp simd reduction(+:gx,gy)
      for (int j = 0; j < N; j++) { const double dx = ax - Gy[2 * j], dy = ay - Gy[2 * j + 1], t = h1[i][j] * (dx * SX[i][j] + dy * SY[i][j]); gx += dx * ZX[i][j] + t * SX[i][j]; gy += dy * ZY[i][j] + t * SY[i][j]; }
      const double fx = F[2 * i], fy = F[2 * i + 1]; f2 += fx * fx + fy * fy; fg += fx * gx + fy * gy; g[2 * i] = fx + gx; g[2 * i + 1] = fy + gy; g2 += sq(g[2 * i]) + sq(g[2 * i + 1]); }
    return 1e6 / N / rs * (V + v0) - K * (lap + f2 + 2 * fg);
  }
};
// tw = [n, dt, w, m, c, t_0 .. t_{n-1}] as in clock.h; tw[5 ...] all zero but the last gives the midpoint form
struct CheapClock {
  Cheap C; int n; double dt, w, m, c, t[16];
  CheapClock(const double *par, const double *a) : C(par), n(int(a[0])), dt(a[1]), w(a[2]), m(a[3]), c(a[4]) { std::copy(a + 5, a + 5 + n, t); }
  double chi(const Gas &G, const double *x) const {
    double y[H], d[H], g2, s = 0; std::copy(x, x + H, y);
    for (int q = 0;; q++) { const double B = C(G, y, d, g2); s -= t[q] * w * std::tanh((B - m) / (1 + g2 / c) / w); if (q == n - 1) return s;
      for (int i = 0; i < N; i++) { const double v = sq(d[2 * i]) + sq(d[2 * i + 1]), f = 4 * C.K * dt / (1 + std::sqrt(1 + 4 * C.K * dt * v)); y[2 * i] += f * d[2 * i]; y[2 * i + 1] += f * d[2 * i + 1]; } }
  }
};
extern "C" {
void cheap_eval(double rs, const double *b, const double *f, const double *c, int nc, int kind, const double *par, const double *tw, int m, const double *x, double *out, double *g) {
#pragma omp parallel
  { Gas G(rs, b, f, c, nc, kind); CheapClock Q(par, tw);
#pragma omp for schedule(static)
    for (int s = 0; s < m; s++) { double g2; out[3 * s] = Q.C(G, x + (long)s * H, g + (long)s * H, g2); out[3 * s + 1] = g2; out[3 * s + 2] = Q.chi(G, x + (long)s * H); } }
}
void cheap_svmc(double rs, const double *b, const double *f, const double *c, int nc, int kind, const double *par, const double *tw, int chains, long seed, int burn, int count, int thin, int sub, double step, double *x, double *xs, double *acc) {
#pragma omp parallel for schedule(dynamic, 1)
  for (int ch = 0; ch < chains; ch++) { Gas G(rs, b, f, c, nc, kind); CheapClock Q(par, tw); surrogate(G, [&](const double *q) { return Q.chi(G, q); }, seed + 7919L * ch, burn, count, thin, sub, step, x + ch * H, xs + (long)ch * count * H, acc + 2 * ch); }
}
}
