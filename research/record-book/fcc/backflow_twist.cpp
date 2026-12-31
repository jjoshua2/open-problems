// Does a better state have a smaller shell factor? VMC of the 3D electron gas with backflow at a chosen real boundary
// condition. Same determinants and RPA pair factor as heg3d.cpp, with x_i = r_i + sum_j eta(r_ij) r_ij, eta(r) = A
// exp(-(r/w)^2) (1-(r/rc)^2)^2, A = a_unlike or a_like. Kinetic energy: pair factor analytic, determinant by central
// differences. Usage: backflow_twist scan  sc nu nd rs samples seed t1 t2 t3 w/rs a_unlike a_like [more pairs]
// (reweighted energies of several amplitudes)
//        backflow_twist run   sc nu nd rs samples seed t1 t2 t3 w/rs a_unlike a_like
#define main main_heg3d
#include "heg3d.cpp"
#undef main
double au = 0, al = 0, wb = 1;
inline double eta(double r2, bool like) {
  double A = like ? al : au;
  if (r2 >= rc * rc || A == 0) return 0;
  double c = 1 - r2 / (rc * rc);
  return A * exp(-r2 / (wb * wb)) * c * c;
}
inline bool like(int i, int j) { return (i < Ns[0]) == (j < Ns[0]); }
struct S {
  vd r, x;
  double ld;
  vd ec, es, RC, RS;
  Rng g;
}; // positions, backflow positions, log|det|, density waves
struct Q {
  vd pc, ps, c, s, f, gx, gy, gz, M;
  Q() {
    int w = 2 * nmax + 1;
    pc.resize(3 * w);
    ps.resize(3 * w);
    int m = max(max(ko[0].m, ko[1].m), max(ke.m, kj.m));
    c.resize(m);
    s.resize(m);
    f.resize(Nmax + 2);
    gx = gy = gz = f;
    M.resize(Nmax * Nmax);
  }
};
double logdet(const double *x, Q &t) {
  double L = 0;
  for (int s = 0, o = 0; s < 2; o += Ns[s], s++) {
    int n = Ns[s];
    double *M = t.M.data();
    for (int i = 0; i < n; i++) {
      phases(x + 3 * (o + i), t.pc.data(), t.ps.data());
      ek(ko[s], t.pc.data(), t.ps.data(), t.c.data(), t.s.data());
      double *f = M + i * n;
      if (o0) f[0] = 1;
      for (int k = o0; k < ko[s].m; k++) {
        f[2 * k - o0] = t.c[k];
        f[2 * k - o0 + 1] = t.s[k];
      }
    }
    for (int k = 0; k < n; k++) {
      int q = k;
      for (int i = k + 1; i < n; i++)
        if (fabs(M[i * n + k]) > fabs(M[q * n + k])) q = i;
      if (q != k)
        for (int j = k; j < n; j++) swap(M[k * n + j], M[q * n + j]);
      double d = M[k * n + k];
      L += log(fabs(d));
      d = 1 / d;
      for (int i = k + 1; i < n; i++) {
        double f = M[i * n + k] * d;
        if (f != 0)
          for (int j = k + 1; j < n; j++) M[i * n + j] -= f * M[k * n + j];
      }
    }
  }
  return L;
}
void shift(const S &w, int i, const double *y, double *x) { // backflow positions after electron i moves to y
  for (int a = 0; a < 3 * N; a++) x[a] = w.x[a];
  double e[3] = {y[0], y[1], y[2]};
  const double *ri = &w.r[3 * i];
  for (int j = 0; j < N; j++) {
    if (j == i) continue;
    const double *rj = &w.r[3 * j];
    bool lk = like(i, j);
    double a = ri[0] - rj[0], b = ri[1] - rj[1], c = ri[2] - rj[2];
    minimg(a, b, c);
    double h = eta(a * a + b * b + c * c, lk);
    x[3 * j] += h * a;
    x[3 * j + 1] += h * b;
    x[3 * j + 2] += h * c;
    a = y[0] - rj[0];
    b = y[1] - rj[1];
    c = y[2] - rj[2];
    minimg(a, b, c);
    h = eta(a * a + b * b + c * c, lk);
    x[3 * j] -= h * a;
    x[3 * j + 1] -= h * b;
    x[3 * j + 2] -= h * c;
    e[0] += h * a;
    e[1] += h * b;
    e[2] += h * c;
  }
  for (int a = 0; a < 3; a++) x[3 * i + a] = e[a];
}
void fresh(S &w, Q &t) {
  w.x = w.r;
  for (int i = 0; i < N; i++)
    for (int j = 0; j < N; j++)
      if (j != i) {
        double a = w.r[3 * i] - w.r[3 * j], b = w.r[3 * i + 1] - w.r[3 * j + 1], c = w.r[3 * i + 2] - w.r[3 * j + 2];
        minimg(a, b, c);
        double h = eta(a * a + b * b + c * c, like(i, j));
        w.x[3 * i] += h * a;
        w.x[3 * i + 1] += h * b;
        w.x[3 * i + 2] += h * c;
      }
  w.ld = logdet(w.x.data(), t);
  int m = kj.m;
  w.ec.resize(N * m);
  w.es.resize(N * m);
  w.RC.assign(m, 0);
  w.RS.assign(m, 0);
  for (int i = 0; i < N; i++) {
    phases(&w.r[3 * i], t.pc.data(), t.ps.data());
    ek(kj, t.pc.data(), t.ps.data(), &w.ec[i * m], &w.es[i * m]);
    for (int k = 0; k < m; k++) {
      w.RC[k] += w.ec[i * m + k];
      w.RS[k] += w.es[i * m + k];
    }
  }
}
void pairs(const S &w, int i, const double *x, double &u, double *g, double *lap) {
  static thread_local W z;
  z.r = w.r;
  jsr(z, i, x, u, g, lap);
}
double local(S &w, Q &t, double *Tout = 0) { // local energy
  double h = 1e-3 * rs, kin = 0, L0 = w.ld;
  vd x(3 * N);
  double pot = 0;
  vd RC(ke.m, 0.0), RS(ke.m, 0.0);
  int m = kj.m;
  for (int i = 0; i < N; i++) {
    const double *r = &w.r[3 * i];
    double gd[3], lp = 0;
    for (int a = 0; a < 3; a++) {
      double y[3] = {r[0], r[1], r[2]};
      y[a] = r[a] + h;
      shift(w, i, y, x.data());
      double p = logdet(x.data(), t);
      y[a] = r[a] - h;
      shift(w, i, y, x.data());
      double q = logdet(x.data(), t);
      gd[a] = (p - q) / (2 * h);
      lp += (p + q - 2 * L0) / (h * h);
    }
    double u, g[3], l;
    pairs(w, i, r, u, g, &l);
    const double *c = &w.ec[i * m], *s = &w.es[i * m];
    for (int k = 0; k < m; k++) {
      double a = 2 * kj.c[k] * (w.RS[k] * c[k] - w.RC[k] * s[k]);
      g[0] -= a * kj.kx[k];
      g[1] -= a * kj.ky[k];
      g[2] -= a * kj.kz[k];
      double k2 = kj.kx[k] * kj.kx[k] + kj.ky[k] * kj.ky[k] + kj.kz[k] * kj.kz[k];
      l -= 2 * kj.c[k] * k2 * (1 - (w.RC[k] * c[k] + w.RS[k] * s[k]));
    }
    double v2 = 0;
    for (int a = 0; a < 3; a++) v2 += (gd[a] + g[a]) * (gd[a] + g[a]);
    kin -= .5 * (lp + l + v2);
    phases(r, t.pc.data(), t.ps.data());
    ek(ke, t.pc.data(), t.ps.data(), t.c.data(), t.s.data());
    for (int k = 0; k < ke.m; k++) {
      RC[k] += t.c[k];
      RS[k] += t.s[k];
    }
    for (int j = 0; j < i; j++) {
      double a = r[0] - w.r[3 * j], b = r[1] - w.r[3 * j + 1], d = r[2] - w.r[3 * j + 2];
      minimg(a, b, d);
      double q = sqrt(a * a + b * b + d * d);
      if (q < rc) pot += erfc(kapE * q) / q;
    }
  }
  double kk = 0;
  for (int k = 0; k < ke.m; k++) kk += ke.c[k] * (RC[k] * RC[k] + RS[k] * RS[k]);
  if (Tout) *Tout = kin;
  return kin + pot + kk - kapE * N / sqrt(PI) - PI * N * (double)N / (2 * V * kapE * kapE);
}
double sweep(S &w, Q &t, double sd) {
  int acc = 0, m = kj.m;
  vd x(3 * N), c(m), s(m);
  for (int i = 0; i < N; i++) {
    double *r = &w.r[3 * i], y[3];
    for (int a = 0; a < 3; a++) y[a] = r[a] + sd * w.g.g();
    shift(w, i, y, x.data());
    double L = logdet(x.data(), t), u0, u1, g[3];
    pairs(w, i, r, u0, g, 0);
    pairs(w, i, y, u1, g, 0);
    double dJ = u0 - u1;
    phases(y, t.pc.data(), t.ps.data());
    ek(kj, t.pc.data(), t.ps.data(), c.data(), s.data());
    for (int k = 0; k < m; k++) {
      double nc = w.RC[k] - w.ec[i * m + k] + c[k], ns = w.RS[k] - w.es[i * m + k] + s[k];
      dJ -= kj.c[k] * (nc * nc + ns * ns - w.RC[k] * w.RC[k] - w.RS[k] * w.RS[k]);
    }
    if (log(1 - w.g.u()) < 2 * (L - w.ld + dJ)) {
      acc++;
      w.ld = L;
      w.x = x;
      for (int a = 0; a < 3; a++) r[a] = y[a];
      for (int k = 0; k < m; k++) {
        w.RC[k] += c[k] - w.ec[i * m + k];
        w.RS[k] += s[k] - w.es[i * m + k];
        w.ec[i * m + k] = c[k];
        w.es[i * m + k] = s[k];
      }
    }
  }
  return acc / (double)N;
}
int main(int ac, char **av) {
  string mode = av[1];
  fcc = string(av[2]) == "fcc";
  Ns[0] = atoi(av[3]);
  Ns[1] = atoi(av[4]);
  rs = atof(av[5]);
  int n = atoi(av[6]);
  unsigned long seed = strtoul(av[7], 0, 10);
  for (int a = 0; a < 3; a++) tw[a] = atoi(av[8 + a]);
  double wr = atof(av[11]);
  N = Ns[0] + Ns[1];
  Nmax = max(Ns[0], Ns[1]);
  setup();
  wb = wr * rs;
  if (mode == "run") {
    au = atof(av[12]);
    al = atof(av[13]);
  }
  double tf = 0;
  for (int s = 0; s < 2; s++)
    for (int i = 0; i < ko[s].m; i++) tf += ko[s].c[i];
  S w;
  Q t;
  w.g.seed(seed * 7919 + 13);
  w.r.resize(3 * N);
  for (int i = 0; i < N; i++) {
    double f[3] = {w.g.u(), w.g.u(), w.g.u()};
    for (int a = 0; a < 3; a++) w.r[3 * i + a] = f[0] * A[0][a] + f[1] * A[1][a] + f[2] * A[2][a];
  }
  fresh(w, t);
  double sd = .45 * rs;
  for (int k = 0; k < 300; k++) {
    double a = 0;
    for (int q = 0; q < 2; q++) a += sweep(w, t, sd) / 2;
    if (k < 150) sd *= a > .5 ? 1.05 : .95;
    if (k % 50 == 49) fresh(w, t);
  }
  const int nb = 6;
  double t0 = omp_get_wtime();
  if (mode == "run") {
    vd e;
    double acc = 0, m1 = 0, m2 = 0, mt = 0;
    for (int k = 0; k < n; k++) {
      for (int q = 0; q < nb; q++) acc += sweep(w, t, sd);
      if (k % 10 == 9) fresh(w, t);
      double T, E = local(w, t, &T);
      e.push_back(E / N);
      m1 += E;
      m2 += E * E;
      mt += T;
    }
    double m, s;
    blockstat(e, m, s);
    m1 /= n;
    printf("twist %d%d%d rs %g N %d w %.2f a %.4f %.4f  free %.3f  E/N %.3f +- %.3f uHa  var/N %.4g  T/N %.2f  acc "
           "%.2f  samples %d  time %.0f s\n",
           tw[0], tw[1], tw[2], rs, N, wr, au, al, 1e6 * tf / N, 1e6 * m, 1e6 * s, (m2 / n - m1 * m1) / N,
           1e6 * mt / n / N, acc / n / nb, n, omp_get_wtime() - t0);
    return 0;
  }
  // scan: configurations from the plain state, reweighted to a grid of amplitudes
  vector<pair<double, double>> G = {{0, 0}};
  for (int a = 12; a + 1 < ac; a += 2) G.push_back({atof(av[a]), atof(av[a + 1])});
  int ng = G.size();
  vector<vd> E(ng), lw(ng);
  for (int k = 0; k < n; k++) {
    au = al = 0;
    fresh(w, t);
    for (int q = 0; q < nb; q++) sweep(w, t, sd);
    S z = w;
    double l0 = 0;
    for (int g = 0; g < ng; g++) {
      au = G[g].first;
      al = G[g].second;
      fresh(z, t);
      if (!g) l0 = z.ld;
      lw[g].push_back(2 * (z.ld - l0));
      E[g].push_back(local(z, t) / N);
    }
  }
  for (int g = 0; g < ng; g++) {
    double sw = 0, se = 0, s2 = 0, mx = -1e9;
    for (double l : lw[g]) mx = max(mx, l);
    for (int k = 0; k < n; k++) {
      double a = exp(lw[g][k] - mx);
      sw += a;
      s2 += a * a;
      se += a * E[g][k];
    }
    double m = se / sw, v = 0, d = 0;
    double m0 = 0;
    for (double x : E[0]) m0 += x / n;
    for (int k = 0; k < n; k++) {
      double a = exp(lw[g][k] - mx) / sw;
      v += a * (E[g][k] - m) * (E[g][k] - m);
      double q = a * (E[g][k] - m) - (E[0][k] - m0) / n;
      d += q * q;
    }
    printf("twist %d%d%d rs %g w %.2f a %.3f %.3f  E/N %.2f  change %.2f +- %.2f uHa  var/N %.4g  kept %.2f\n", tw[0],
           tw[1], tw[2], rs, wr, G[g].first, G[g].second, 1e6 * m, 1e6 * (m - m0), 1e6 * sqrt(d), v * N,
           sw * sw / s2 / n);
  }
  printf("time %.0f s\n", omp_get_wtime() - t0);
}
