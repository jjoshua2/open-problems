// The state dressed with its own local energy, read along the path the electrons drift:
//   log psi' = log psi - sum_k t_k A(x_k),   x_0 = x,  x_{k+1} = x_k + limited 2 K dt grad log psi(x_k),
//   A = w tanh(q / w),  q = (E_L - m) / (1 + |grad log psi|^2 / c)        (bounded, and fades to zero at the zeros of
//   psi).
// E_L in uHa per electron, K = 5e5 / (N rs^2) in the same units for positions in rs.  tw = [n, dt, w, m, c, t_0 ..
// t_{n-1}], and one more number, the c of the drift, when w < 0. w > 0: the first form, w tanh(q / w).  w < 0: u / (1 +
// |grad|^2 / c + (u / w)^2), u = E_L - m: falls back to zero where E_L diverges, so its slope stays bounded
// (|slope| <= |w| sqrt(c) / 2 at a zero, however strongly E_L diverges there).
static inline double shape(double u, double g2, double w, double c) {
  return w > 0 ? w * std::tanh(u / (1 + g2 / c) / w) : u / (1 + g2 / c + sq(u / w));
}
// drift for the time dt.  w > 0: 2 K dt g_i limited electron by electron, which jumps at a zero of psi.  w < 0: 2 K dt
// g / (1 + |g|^2 / c), which passes through zero there.
static inline void move(double K, double dt, double w, double c, const double *d, double g2, double *y) {
  if (w < 0) {
    const double f = 2 * K * dt / (1 + g2 / c);
    for (int i = 0; i < H; i++) y[i] += f * d[i];
    return;
  }
  for (int i = 0; i < N; i++) {
    const double v = sq(d[2 * i]) + sq(d[2 * i + 1]), f = 4 * K * dt / (1 + std::sqrt(1 + 4 * K * dt * v));
    y[2 * i] += f * d[2 * i];
    y[2 * i + 1] += f * d[2 * i + 1];
  }
}
struct Clock {
  int n;
  double dt, w, m, c, c2, t[16], K;
  Clock(const double *a, double rs) : n(int(a[0])), dt(a[1]), w(a[2]), m(a[3]), c(a[4]), K(5e5 / N / (rs * rs)) {
    std::copy(a + 5, a + 5 + n, t);
    c2 = w < 0 ? a[5 + n] : c;
  }
  // A(x_k) for all k; o, g are those of the starting point
  void path(const Gas &G, const double *x, double *A, double *o, double *g) const {
    double y[H], p[6], d[H];
    std::copy(x, x + H, y);
    G.full(y, o, g);
    std::copy(o, o + 6, p);
    std::copy(g, g + H, d);
    for (int k = 0;; k++) {
      A[k] = shape(p[4] - m, p[3], w, c);
      if (k == n - 1) return;
      move(K, dt, w, c2, d, p[3], y);
      G.full(y, p, d);
    }
  }
  double chi(const Gas &G, const double *x, double *o, double *g) const {
    double A[16], s = 0;
    path(G, x, A, o, g);
    for (int k = 0; k < n; k++) s -= t[k] * A[k];
    return s;
  }
};
// nd random orthonormal directions (all coordinates if nd >= H), scaled so that sums over them are unbiased for sums
// over all coordinates
static int frame(int nd, long seed, vector<double> &Z, double &scale) {
  if (nd <= 0 || nd >= H) {
    Z.assign(H * H, 0.);
    for (int i = 0; i < H; i++) Z[i * H + i] = 1;
    scale = 1;
    return H;
  }
  Z.resize(nd * H);
  std::mt19937_64 r(seed * 1000003L + 17);
  std::normal_distribution<> nn;
  for (int a = 0; a < nd; a++) {
    double *z = &Z[a * H];
    for (int i = 0; i < H; i++) z[i] = nn(r);
    for (int rep = 0; rep < 2; rep++)
      for (int b = 0; b < a; b++) {
        double p = 0;
        for (int i = 0; i < H; i++) p += z[i] * Z[b * H + i];
        for (int i = 0; i < H; i++) z[i] -= p * Z[b * H + i];
      }
    double p = 0;
    for (int i = 0; i < H; i++) p += z[i] * z[i];
    p = 1 / std::sqrt(p);
    for (int i = 0; i < H; i++) z[i] *= p;
  }
  scale = double(H) / nd;
  return nd;
}
// The same target with the factor tested only once per `sub` cheap moves (surrogate transitions): `sub` Metropolis
// moves for psi_theta^2 (move type drawn at random, so the whole chain of moves is reversible for psi_theta^2), then
// the end point is accepted with exp(2 chi_new - 2 chi_old).  thin counts such rounds.
template <class Chi>
static void surrogate(const Gas &G0, Chi chi, long seed, int burn, int count, int thin, int sub, double step, double *X,
                      double *xs, double *acc) {
  std::mt19937_64 r(seed);
  std::normal_distribution<> nn;
  std::uniform_real_distribution<> un;
  const std::unique_ptr<Fast> Q(new Fast(G0));
  const Fast &G = *Q;
  double y[H], z[H], sg, l = G.value(X, sg), s = chi(X);
  long a = 0, a1 = 0;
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
      double lz = G.value(z, sg);
      if (std::log(un(r)) < 2 * (lz - ly)) {
        for (int i = 0; i < H; i++) y[i] = z[i] - G.L * std::nearbyint(z[i] / G.L);
        ly = lz;
        a1 += it >= 0;
      }
    }
    double sy = chi(y);
    if (std::log(un(r)) < 2 * (sy - s)) {
      std::copy(y, y + H, X);
      l = ly;
      s = sy;
      a += it >= 0;
    }
    if (it >= 0 && it % thin == thin - 1) std::copy(X, X + H, xs + (it / thin) * H);
  }
  acc[0] = double(a1) / (double(count) * thin * sub);
  acc[1] = double(a) / (double(count) * thin);
}
extern "C" {
void fast_values(double rs, const double *b, const double *f, const double *c, int nc, int kind, int m, const double *x,
                 double *o) {
#pragma omp parallel
  {
    Gas G(rs, b, f, c, nc, kind);
    const std::unique_ptr<Fast> Q(new Fast(G));
#pragma omp for schedule(static)
    for (int i = 0; i < m; i++) o[2 * i] = Q->value(x + (long)i * H, o[2 * i + 1]);
  }
}
// A_k and their slopes along nd random directions (central differences, step h; slopes scaled so that their squares add
// up to |grad A|^2 on average)
void clocks(double rs, const double *b, const double *f, const double *c, int nc, int kind, const double *tw, int m,
            const double *x, int nd, double h, double *e, double *a, double *da) {
  Clock C(tw, rs);
#pragma omp parallel
  {
    Gas G(rs, b, f, c, nc, kind);
#pragma omp for schedule(dynamic, 1)
    for (int s = 0; s < m; s++) {
      double y[H], o[6], g[H], u[16], v[16], sc;
      const double *X = x + (long)s * H;
      vector<double> Z;
      int D = frame(nd, s, Z, sc);
      C.path(G, X, a + s * C.n, o, g);
      e[s] = o[4];
      for (int i = 0; i < D; i++) {
        const double *z = &Z[i * H];
        for (int j = 0; j < H; j++) y[j] = X[j] + h * z[j];
        C.path(G, y, u, o, g);
        for (int j = 0; j < H; j++) y[j] = X[j] - h * z[j];
        C.path(G, y, v, o, g);
        for (int k = 0; k < C.n; k++) da[((long)s * C.n + k) * D + i] = std::sqrt(sc) * (u[k] - v[k]) / (2 * h);
      }
    }
  }
}
// The dressed state may keep a frozen reference phi inside the factor while the state in front is refitted: psi' =
// psi_theta exp(-sum t_k A[phi](x_k)). b, f, c describe psi_theta; br, fr, cr the reference (the same pointers give the
// plain one-state form).
void dvmc(double rs, const double *b, const double *f, const double *c, const double *br, const double *fr,
          const double *cr, int nc, int kind, const double *tw, int chains, long seed, int burn, int count, int thin,
          double step, double *x, double *xs, double *acc) {
  Clock C(tw, rs);
  bool one = b == br;
#pragma omp parallel for schedule(dynamic, 1)
  for (int ch = 0; ch < chains; ch++) {
    Gas G(rs, b, f, c, nc, kind), R(rs, br, fr, cr, nc, kind);
    std::mt19937_64 r(seed + 7919L * ch);
    std::normal_distribution<> nn;
    std::uniform_real_distribution<> un;
    double *X = x + ch * H, y[H], o[6], g[H], sg;
    auto lp = [&](const double *q) {
      double s = C.chi(R, q, o, g);
      return (one ? o[0] : G.eval<double>(q, sg)) + s;
    };
    double l = lp(X);
    long a = 0;
    for (long it = -burn; it < (long)count * thin; it++) {
      double h = step * (it % 5 == 0 ? .35 : it % 5 == 1 ? 1.8 : 1.);
      int w = it % 5 == 1 || it % 5 == 2 ? int(un(r) * N) : -1;
      for (int i = 0; i < H; i++) y[i] = X[i];
      if (w < 0)
        for (int i = 0; i < H; i++) y[i] += h * nn(r);
      else
        for (int d = 0; d < 2; d++) y[2 * w + d] += 4 * h * nn(r);
      double v = lp(y);
      if (std::log(un(r)) < 2 * (v - l)) {
        for (int i = 0; i < H; i++) X[i] = y[i] - G.L * std::nearbyint(y[i] / G.L);
        l = v;
        a += it >= 0;
      }
      if (it >= 0 && it % thin == thin - 1) std::copy(X, X + H, xs + ((long)ch * count + it / thin) * H);
    }
    acc[ch] = double(a) / (count * thin);
  }
}
void svmc(double rs, const double *b, const double *f, const double *c, const double *br, const double *fr,
          const double *cr, int nc, int kind, const double *tw, int chains, long seed, int burn, int count, int thin,
          int sub, double step, double *x, double *xs, double *acc) {
  Clock C(tw, rs);
#pragma omp parallel for schedule(dynamic, 1)
  for (int ch = 0; ch < chains; ch++) {
    Gas G(rs, b, f, c, nc, kind), R(rs, br, fr, cr, nc, kind);
    double o[6], g[H];
    surrogate(
        G, [&](const double *q) { return C.chi(R, q, o, g); }, seed + 7919L * ch, burn, count, thin, sub, step,
        x + ch * H, xs + (long)ch * count * H, acc + 2 * ch);
  }
}
// per configuration: E_L of psi_theta, local energy of psi' (second differences of the factor), E_L + K |grad chi|^2
// (same mean over psi'^2), log psi', chi
void denergy(double rs, const double *b, const double *f, const double *c, const double *br, const double *fr,
             const double *cr, int nc, int kind, const double *tw, int m, const double *x, int nd, double h,
             double *out) {
  Clock C(tw, rs);
  const double K = C.K;
#pragma omp parallel
  {
    Gas G(rs, b, f, c, nc, kind), R(rs, br, fr, cr, nc, kind);
#pragma omp for schedule(dynamic, 1)
    for (int s = 0; s < m; s++) {
      const double *X = x + (long)s * H;
      double y[H], o[6], g[H], q[6], g2[H], sc;
      vector<double> Z;
      int nn = frame(nd, s, Z, sc);
      double c0 = C.chi(R, X, q, g2), lap = 0, s2 = 0, cr = 0;
      G.full(X, o, g);
      for (int i = 0; i < nn; i++) {
        const double *z = &Z[i * H];
        double gz = 0;
        for (int j = 0; j < H; j++) {
          y[j] = X[j] + h * z[j];
          gz += g[j] * z[j];
        }
        double p = C.chi(R, y, q, g2);
        for (int j = 0; j < H; j++) y[j] = X[j] - h * z[j];
        double n = C.chi(R, y, q, g2);
        double d = (p - n) / (2 * h);
        lap += sc * (p + n - 2 * c0) / (h * h);
        s2 += sc * d * d;
        cr += sc * d * gz;
      }
      double *u = out + 5 * (long)s;
      u[0] = o[4];
      u[1] = o[4] - K * (lap + s2 + 2 * cr);
      u[2] = o[4] + K * s2;
      u[3] = o[0] + c0;
      u[4] = c0;
    }
  }
}
}
