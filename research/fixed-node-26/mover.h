// The factor: log|psi'| = log|psi_theta| - T u / (1 + (u / w)^2),  u = E - (n - h) (1 - a(y)) - m,
//   y = x + K T0 (grad U(x) + a(x) grad log|D|(x)),   a = 1 / (1 + near / c),   near = (sum_i |grad_i log|D||^4)^(1/2).
// E is the local energy of phi = e^U D at y and n = -K (lap D + 2 grad U . grad D) / D the part of it that diverges at
// the zeros of D, replaced there by the constant h.  u and y are smooth through a zero.
// A form is a row [T, w, T0, c, h].
struct Mover {
  Cheap C;
  double m;
  int nf;
  const double *fm;
  mutable double gd2 = 0;  // |grad log|D||^2 at x in the last call
  static constexpr int W = 5;
  Mover(const double *par, const double *a, int n) : C(par), m(a[0]), nf(n), fm(a + 1) {}
  // log of psi'_k / psi_theta
  void operator()(const Gas &G, const double *x, double *l) const {
    double g[H], gd[H], y[H], e[H], h2, E = 0;
    C(G, x, g, h2, false);
    const double near = C.near;
    gd2 = C.gd2;
    std::copy(C.gd, C.gd + H, gd);
    for (int k = 0; k < nf; k++) {
      const double *q = fm + W * k;
      if (q[0] == 0) {  // a plain state: only gd2 is wanted
        l[k] = 0;
        continue;
      }
      if (!k || !std::equal(q + 2, q + 4, q + 2 - W)) {
        const double b = near / (near + q[3]);
        for (int i = 0; i < H; i++) y[i] = x[i] + C.K * q[2] * (g[i] - b * gd[i]);
        E = C(G, y, e, h2, true);
      }
      const double u = E - (C.nodal - q[4]) * C.near / (C.near + q[3]) - m;
      l[k] = -q[0] * u / (1 + sq(u / q[1]));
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
// Samples of p(x) = sum_k psi'_k^2 exp(-2 f_k) (1 + guide |grad log|D||^2); with guide > 0 the zeros are visited more
// often, and averages over psi'^2 weight each sample with 1 / (1 + guide |grad log|D||^2).  A round is `sub` cheap
// moves for psi_theta^2 with one test of p / psi_theta^2, then `direct` moves tested with p itself: the ratio p /
// psi_theta^2 is unbounded at the zeros of psi_theta, so chains need the direct moves there.
void mover_sample(double rs, const double *b, const double *f, const double *c, int nc, int kind, const double *par,
                  const double *a, int nf, const double *fr, int chains, long seed, int burn, int count, int thin,
                  int sub, int direct, double step, double guide, double *X_, double *xs, double *acc) {
#pragma omp parallel for schedule(dynamic, 1)
  for (int ch = 0; ch < chains; ch++) {
    Gas G(rs, b, f, c, nc, kind);
    const std::unique_ptr<Fast> Q(new Fast(G));
    Mover M(par, a, nf);
    std::mt19937_64 r(seed + 7919L * ch);
    std::normal_distribution<> nn;
    std::uniform_real_distribution<> un;
    double *X = X_ + (long)ch * H, y[H], z[H], sg, lk[64];
    long a0 = 0, a1 = 0, a2 = 0;
    auto chi = [&](const double *q) {
      M(G, q, lk);
      return mixture(nf, lk, fr) + std::log1p(guide * M.gd2);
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
// `moves` Metropolis steps for psi'^2 with a Gaussian displacement of all electrons at once, as QMBL's verifier
// samples. L: log|psi'| at the end, acc: accepted moves per chain
void mover_walk(double rs, const double *b, const double *f, const double *c, int nc, int kind, const double *par,
                const double *a, int chains, long seed, int moves, double step, double *X_, double *L, double *acc) {
#pragma omp parallel
  {
    Gas G(rs, b, f, c, nc, kind);
    const std::unique_ptr<Fast> Q(new Fast(G));
    Mover M(par, a, 1);
#pragma omp for schedule(dynamic, 1)
    for (int ch = 0; ch < chains; ch++) {
      std::mt19937_64 r(seed + 7919L * ch);
      std::normal_distribution<> nn;
      std::uniform_real_distribution<> un;
      double *X = X_ + (long)ch * H, y[H], sg, l, lt = Q->value(X, sg);
      M(G, X, &l);
      l += lt;
      acc[ch] = 0;
      for (int it = 0; it < moves; it++) {
        for (int i = 0; i < H; i++) {
          y[i] = X[i] + step * nn(r);
          y[i] -= G.L * std::floor(y[i] / G.L);
        }
        double q;
        lt = Q->value(y, sg);
        M(G, y, &q);
        q += lt;
        if (std::log(un(r)) < 2 * (q - l)) {
          std::copy(y, y + H, X);
          l = q;
          acc[ch]++;
        }
      }
      L[ch] = l;
    }
  }
}
// Per configuration: log psi_theta, sign, E_L of psi_theta; then for every form log|psi'|,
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
      double y[H], o[6], g[H], l0[64], l[64], S[64] = {}, sc, *q = out + (long)s * (3 + 3 * nf);
      vector<double> Z;
      const int D = frame(nd, s, Z, sc);
      G.full(X, o, g);
      M(G, X, l0);
      for (int j = 0; j < D; j++) {
        for (int i = 0; i < H; i++) y[i] = X[i] + h * Z[j * H + i];
        M(G, y, l);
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
// per configuration: -K lap psi / psi of psi_theta and of psi' for every form, from central differences of psi itself
// with step h along the coordinates, as the verifier's gate takes them
void mover_paths(double rs, const double *b, const double *f, const double *c, int nc, int kind, const double *par,
                 const double *a, int nf, int m, const double *x, double h, double *out) {
#pragma omp parallel
  {
    Gas G(rs, b, f, c, nc, kind);
    const std::unique_ptr<Fast> Q(new Fast(G));
    Mover M(par, a, nf);
#pragma omp for schedule(dynamic, 1)
    for (int s = 0; s < m; s++) {
      const double *X = x + (long)s * H;
      double y[H], l0[64], l[64], S[65] = {}, t, ty;
      M(G, X, l0);
      const double lt = Q->value(X, t);
      std::copy(X, X + H, y);
      for (int i = 0; i < H; i++)
        for (int e = -1; e < 2; e += 2) {
          y[i] = X[i] + e * h;
          const double ly = Q->value(y, ty), r = ty * t * std::exp(ly - lt);
          M(G, y, l);
          S[0] += r - 1;
          for (int k = 0; k < nf; k++) S[k + 1] += r * std::exp(l[k] - l0[k]) - 1;
          y[i] = X[i];
        }
      for (int k = 0; k <= nf; k++) out[(long)s * (nf + 1) + k] = -M.C.K * S[k] / (h * h);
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
      double y[H], o[6], g[H], l0[64], l[64], S[64] = {}, t, sc, *q = out + (long)s * (3 + 3 * nf);
      G.full(X, o, g);
      M(G, X, l0);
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
            M(G, y, l);
            v0 += r - 1;
            for (int k = 0; k < nf; k++) v[k] += r * std::exp(l[k] - l0[k]) - 1;
          }
          for (int k = 0; k < nf; k++) S[k] += sc * (v[k] - v0);
        }
      }
      q[0] = o[0];
      q[1] = o[1];
      q[2] = o[4];
      for (int k = 0; k < nf; k++) {
        q[3 + 3 * k] = lt + l0[k];
        q[4 + 3 * k] = t;
        q[5 + 3 * k] = h > 0 ? o[4] - K * S[k] / (h * h) : 0;
      }
    }
  }
}
// puts the electrons in `n` classes of equal size whose members are far apart: random at first, then swaps that lower
// the sum of 1 / (r^2 + 0.3)^2 over the pairs of a class
static void far_apart(const double *x, double L, int n, std::mt19937_64 &r, int *c) {
  vector<double> w(N * N, 0.), M(N * n, 0.);
  for (int i = 0; i < N; i++)
    for (int j = 0; j < i; j++) {
      double dx = x[2 * i] - x[2 * j], dy = x[2 * i + 1] - x[2 * j + 1];
      dx -= L * std::round(dx / L);
      dy -= L * std::round(dy / L);
      w[i * N + j] = w[j * N + i] = 1 / sq(dx * dx + dy * dy + .3);
    }
  for (int i = 0; i < N; i++) c[i] = i % n;
  std::shuffle(c, c + N, r);
  for (int i = 0; i < N; i++)
    for (int j = 0; j < N; j++) M[i * n + c[j]] += w[i * N + j];  // what electron i has to do with class c
  bool moved = true;
  for (int sweep = 0; sweep < 8 && moved; sweep++) {
    moved = false;
    for (int i = 0; i < N; i++)
      for (int j = 0; j < i; j++) {
        const int a = c[i], b = c[j];
        if (a == b || M[i * n + b] + M[j * n + a] - 2 * w[i * N + j] > M[i * n + a] + M[j * n + b] - 1e-12) continue;
        for (int l = 0; l < N; l++) {
          const double d = w[l * N + j] - w[l * N + i];
          M[l * n + a] += d;
          M[l * n + b] -= d;
        }
        std::swap(c[i], c[j]);
        moved = true;
      }
  }
}
// Per configuration: log psi_theta, sign, E_L of psi_theta, then for every form log|psi'| - log|psi_theta| and an
// estimate of its Laplacian; g: gradient of log|psi_theta|.  Central second differences with step h along few probes:
// random signs on one coordinate of all electrons of a class.  The electrons of a class are far apart, where the second
// derivatives between two of them are small, so the estimate has no bias and little noise.
void mover_probe(double rs, const double *b, const double *f, const double *c, int nc, int kind, const double *par,
                 const double *a, int nf, int m, const double *x, int n, long seed, double h, double *out, double *g) {
#pragma omp parallel
  {
    Gas G(rs, b, f, c, nc, kind);
    Mover M(par, a, nf);
#pragma omp for schedule(dynamic, 1)
    for (int s = 0; s < m; s++) {
      const double *X = x + (long)s * H;
      double y[H], o[6], l0[64], l[64], S[64] = {}, *q = out + (long)s * (3 + 2 * nf);
      int cl[N];
      std::mt19937_64 r(seed + 7919L * s);
      G.full(X, o, g + (long)s * H);
      M(G, X, l0);
      far_apart(X, G.L, n, r, cl);
      double z[H];
      for (int i = 0; i < H; i++) z[i] = r() >> 63 ? h : -h;
      for (int p = 0; p < 2 * n; p++)
        for (int e = -1; e < 2; e += 2) {
          std::copy(X, X + H, y);
          for (int i = 0; i < N; i++)
            if (cl[i] == p / 2) y[2 * i + p % 2] += e * z[2 * i + p % 2];
          M(G, y, l);
          for (int k = 0; k < nf; k++) S[k] += l[k] - l0[k];
        }
      std::copy(o, o + 2, q);
      q[2] = o[4];
      for (int k = 0; k < nf; k++) {
        q[3 + 2 * k] = l0[k];
        q[4 + 2 * k] = S[k] / (h * h);
      }
    }
  }
}
}
