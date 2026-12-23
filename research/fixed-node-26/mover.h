// The factor in the forms compared here.  u = E_phi - m and d = |grad log|D||^2 (large near the zeros only) at x_mid =
// x + K T0 g(x) / (1 + |g(x)|^2 / c2), g = grad log phi:
//   psi' = psi_theta exp(-T A) (1 - Tn b u(x)),    A = u / (1 + ((d / c)^2 + (u / w)^2)^s)^(1/s),    b = z / (1 + z),
//   z = (d(x) / cn)^2.
// s = 1 is the Lorentz form, s = 2 stays linear longer; both fall back to zero for |u| >> w and at the zeros of phi.  c
// < 0 fades with |g|^2 / |c| instead of (d / c)^2 (first smooth form). Tn > 0 also moves the zeros: at a zero of phi
// psi' ~ phi - Tn (H - m) phi, a short step of the propagator.  form = [T, Tn, w, c, cn, s, T0, c2]; neighbours with
// equal T0, c2 share the path.
struct Mover {
  Cheap C;
  double m;
  int nf;
  const double *fm;
  bool node = false;
  static constexpr int W = 8;
  Mover(const double *par, const double *a, int n) : C(par), m(a[0]), nf(n), fm(a + 1) {
    for (int k = 0; k < n; k++) node = node || fm[W * k + 1];
  }
  // x + drift for the time T0 / 2.  c2 > 0: K T0 g / (1 + |g|^2 / c2), smooth through the zeros.  c2 = 0: limited
  // electron by electron, c2 < 0: limited with the whole |g|^2 / |c2|, both by the exact solution of d' = 2 K / d next
  // to a zero: points on the two sides of a zero move apart, so the factor jumps where psi' = 0 (psi' stays continuous,
  // with a kink at its zero).
  void drift(double t, double c2, const double *x, const double *g, double g2, double *y) const {
    const double a = 2 * C.K * t;
    if (c2 == 0)
      for (int i = 0; i < N; i++) {
        const double f = a / (1 + std::sqrt(1 + a * (sq(g[2 * i]) + sq(g[2 * i + 1]))));
        y[2 * i] = x[2 * i] + f * g[2 * i];
        y[2 * i + 1] = x[2 * i + 1] + f * g[2 * i + 1];
      }
    else {
      const double f = c2 > 0 ? .5 * a / (1 + g2 / c2) : a / (1 + std::sqrt(1 + a * g2 / -c2));
      for (int i = 0; i < H; i++) y[i] = x[i] + f * g[i];
    }
  }
  // log of |psi'_k / psi_theta| and the sign of the ratio
  void operator()(const Gas &G, const double *x, double *l, double *s) const {
    double d[H], y[H], e[H], g2, h2 = 0, u = 0, d1 = 0;
    const double u0 = C(G, x, d, g2, node) - m, d0 = C.gd2;
    for (int k = 0; k < nf; k++) {
      const double *q = fm + W * k;
      if (!k || q[6] != q[6 - W] || q[7] != q[7 - W]) {
        drift(q[6], q[7], x, d, g2, y);
        u = C(G, y, e, h2, true) - m;
        d1 = C.gd2;
      }
      const double z = sq(d0 / q[4]), r = 1 - q[1] * u0 * z / (1 + z),
                   v = (q[3] < 0 ? h2 / -q[3] : sq(d1 / q[3])) + sq(u / q[2]);
      l[k] = -q[0] * u / std::pow(1 + std::pow(v, q[5]), 1 / q[5]) + (q[1] ? std::log(std::fabs(r)) : 0.);
      s[k] = q[1] ? std::copysign(1., r) : 1;
    }
  }
};
static inline double mixture(int n, const double *l, const double *f) {
  double m = -1e300, s = 0;
  for (int k = 0; k < n; k++) m = std::max(m, 2 * (l[k] - f[k]));
  for (int k = 0; k < n; k++) s += std::exp(2 * (l[k] - f[k]) - m);
  return m + std::log(s);
}
extern "C" {
// vmc() of engine.cpp with the fast value of a smooth state
void fast_vmc(double rs, const double *b, const double *f, const double *c, int nc, int kind, int chains, long seed,
              int burn, int count, int thin, double step, double *x, double *xs, double *os, double *acc) {
#pragma omp parallel for schedule(dynamic, 1)
  for (int ch = 0; ch < chains; ch++) {
    Gas G(rs, b, f, c, nc, kind);
    const std::unique_ptr<Fast> Q(new Fast(G));
    std::mt19937_64 r(seed + 7919L * ch);
    std::normal_distribution<> nn;
    std::uniform_real_distribution<> un;
    double *X = x + (long)ch * H, y[H], s, g[H];
    double l = Q->value(X, s);
    long a = 0;
    for (long it = -burn; it < (long)count * thin; it++) {
      const double h = step * (it % 5 == 0 ? .35 : it % 5 == 1 ? 1.8 : 1.);
      const int one = it % 5 == 1 || it % 5 == 2 ? int(un(r) * N) : -1;
      std::copy(X, X + H, y);
      if (one < 0)
        for (int i = 0; i < H; i++) y[i] += h * nn(r);
      else
        for (int d = 0; d < 2; d++) y[2 * one + d] += 4 * h * nn(r);
      const double v = Q->value(y, s);
      if (std::log(un(r)) < 2 * (v - l)) {
        for (int i = 0; i < H; i++) X[i] = y[i] - G.L * std::nearbyint(y[i] / G.L);
        l = v;
        a += it >= 0;
      }
      if (it >= 0 && it % thin == thin - 1) {
        const long q = (long)ch * count + it / thin;
        std::copy(X, X + H, xs + q * H);
        G.full(X, os + 6 * q, g);
      }
    }
    acc[ch] = double(a) / (double(count) * thin);
  }
}
// Samples of p(x) = sum_k psi'_k^2 exp(-2 f_k).  A round is `sub` cheap moves for psi_theta^2 with one test of p /
// psi_theta^2, then `direct` moves tested with p itself: the ratio p / psi_theta^2 is unbounded at the zeros of
// psi_theta, so chains need the direct moves there.
void mover_sample(double rs, const double *b, const double *f, const double *c, int nc, int kind, const double *par,
                  const double *a, int nf, const double *fr, int chains, long seed, int burn, int count, int thin,
                  int sub, int direct, double step, double *X_, double *xs, double *acc) {
#pragma omp parallel for schedule(dynamic, 1)
  for (int ch = 0; ch < chains; ch++) {
    Gas G(rs, b, f, c, nc, kind);
    const std::unique_ptr<Fast> Q(new Fast(G));
    Mover M(par, a, nf);
    std::mt19937_64 r(seed + 7919L * ch);
    std::normal_distribution<> nn;
    std::uniform_real_distribution<> un;
    double *X = X_ + (long)ch * H, y[H], z[H], sg, lk[64], sk[64];
    long a0 = 0, a1 = 0, a2 = 0;
    auto chi = [&](const double *q) {
      M(G, q, lk, sk);
      return mixture(nf, lk, fr);
    };
    double l = Q->value(X, sg), s = chi(X);  // s = log(p / psi_theta^2)
    for (long it = -burn; it < (long)count * thin; it++) {
      std::copy(X, X + H, y);
      double ly = l;
      for (int q = 0; q < sub; q++) {
        double u = un(r), h = step * (u < .2 ? .35 : u < .4 ? 1.8 : 1.);
        int w = u >= .2 && u < .6 ? int(un(r) * N) : -1;
        std::copy(y, y + H, z);
        if (w < 0)
          for (int i = 0; i < H; i++) z[i] += h * nn(r);
        else
          for (int d = 0; d < 2; d++) z[2 * w + d] += 4 * h * nn(r);
        double lz = Q->value(z, sg);
        if (std::log(un(r)) < 2 * (lz - ly)) {
          for (int i = 0; i < H; i++) y[i] = z[i] - G.L * std::nearbyint(z[i] / G.L);
          ly = lz;
          a0 += it >= 0;
        }
      }
      double sy = chi(y);
      if (std::log(un(r)) < sy - s) {
        std::copy(y, y + H, X);
        l = ly;
        s = sy;
        a1 += it >= 0;
      }
      for (int q = 0; q < direct; q++) {
        const double h = step * (un(r) < .5 ? .5 : 1.);
        for (int i = 0; i < H; i++) z[i] = X[i] + h * nn(r);
        double lz = Q->value(z, sg), sz = chi(z);
        if (std::log(un(r)) < 2 * (lz - l) + sz - s) {
          for (int i = 0; i < H; i++) X[i] = z[i] - G.L * std::nearbyint(z[i] / G.L);
          l = lz;
          s = sz;
          a2 += it >= 0;
        }
      }
      if (it >= 0 && it % thin == thin - 1) std::copy(X, X + H, xs + ((long)ch * count + it / thin) * H);
    }
    const double R = double(count) * thin;
    acc[3 * ch] = a0 / (R * sub);
    acc[3 * ch + 1] = a1 / R;
    acc[3 * ch + 2] = direct ? a2 / (R * direct) : 0;
  }
}
// Forms with Tn = 0 only.  Per configuration: log psi_theta, sign, E_L of psi_theta; then for every form log|psi'|,
// sign, E_L of psi_theta + K |grad chi|^2 (same mean over psi'^2 as the local energy of psi'), with the gradient of the
// factor from forward differences along nd random orthonormal directions
void mover_action(double rs, const double *b, const double *f, const double *c, int nc, int kind, const double *par,
                  const double *a, int nf, int m, const double *x, int nd, double h, double *out) {
#pragma omp parallel
  {
    Gas G(rs, b, f, c, nc, kind);
    Mover M(par, a, nf);
#pragma omp for schedule(dynamic, 1)
    for (int s = 0; s < m; s++) {
      const double *X = x + (long)s * H;
      double y[H], o[6], g[H], l0[64], l[64], sg[64], S[64] = {}, sc, *q = out + (long)s * (3 + 3 * nf);
      vector<double> Z;
      const int D = frame(nd, s, Z, sc);
      G.full(X, o, g);
      M(G, X, l0, sg);
      for (int j = 0; j < D; j++) {
        for (int i = 0; i < H; i++) y[i] = X[i] + h * Z[j * H + i];
        M(G, y, l, sg);
        for (int k = 0; k < nf; k++) S[k] += sc * sq((l[k] - l0[k]) / h);
      }
      q[0] = o[0];
      q[1] = o[1];
      q[2] = o[4];
      for (int k = 0; k < nf; k++) {
        q[3 + 3 * k] = o[0] + l0[k];
        q[4 + 3 * k] = o[1];
        q[5 + 3 * k] = o[4] + M.C.K * S[k];
      }
    }
  }
}
// per configuration: log psi_theta, sign, E_L of psi_theta; then for every form log|psi'|, sign, E_L of psi' from
// central differences of psi' with step h (h = 0: no E_L) along nd random orthonormal directions (nd = 0: all
// coordinates).  With fewer directions the part of the Laplacian that belongs to psi_theta stays exact and the estimate
// stays unbiased.
void mover_energy(double rs, const double *b, const double *f, const double *c, int nc, int kind, const double *par,
                  const double *a, int nf, int m, const double *x, int nd, double h, double *out) {
#pragma omp parallel
  {
    Gas G(rs, b, f, c, nc, kind);
    const std::unique_ptr<Fast> Q(new Fast(G));
    Mover M(par, a, nf);
    const double K = M.C.K;
#pragma omp for schedule(dynamic, 1)
    for (int s = 0; s < m; s++) {
      const double *X = x + (long)s * H;
      double y[H], o[6], g[H], l0[64], s0[64], l[64], sg[64], S[64] = {}, t, sc, *q = out + (long)s * (3 + 3 * nf);
      G.full(X, o, g);
      M(G, X, l0, s0);
      const double lt = Q->value(X, t);
      if (h > 0) {
        vector<double> Z;
        const int D = frame(nd, s, Z, sc);
        for (int i = 0; i < D; i++) {
          const double *z = &Z[i * H];
          double v[64] = {}, v0 = 0;
          for (int e = -1; e < 2; e += 2) {
            for (int j = 0; j < H; j++) y[j] = X[j] + e * h * z[j];
            double ty;
            const double ly = Q->value(y, ty), r = ty * t * std::exp(ly - lt);
            M(G, y, l, sg);
            v0 += r - 1;
            for (int k = 0; k < nf; k++) v[k] += r * sg[k] * s0[k] * std::exp(l[k] - l0[k]) - 1;
          }
          for (int k = 0; k < nf; k++) S[k] += sc * (v[k] - v0);
        }
      }
      q[0] = o[0];
      q[1] = o[1];
      q[2] = o[4];
      for (int k = 0; k < nf; k++) {
        q[3 + 3 * k] = lt + l0[k];
        q[4 + 3 * k] = t * s0[k];
        q[5 + 3 * k] = h > 0 ? o[4] - K * S[k] / (h * h) : 0;
      }
    }
  }
}
}
