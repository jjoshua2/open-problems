// The missing amplitude of a plain state phi, position by position.  Copies of a walker that starts at x drift, diffuse
// and gain weight with phi as the guide; their mean weight after a long time is Psi0(x) / phi(x) up to a constant, Psi0
// being the lowest state with the zeros of phi.  tau in atomic units, eb in microhartree per electron. out[m][4][steps
// / every]: mean weight of the two halves of the copies, then the plain mean of E_L - eb over the two halves
extern "C" void descend(double rs, const double *b, const double *f, const double *c, int nc, int kind,
                        const double *par, int m, const double *x, long seed, double tau, double eb, int copies,
                        int steps, int every, double *out) {
  const double dt = tau / (rs * rs), ecut = .2 * std::sqrt(N / dt) / (rs * rs) * 1e6 / N, conv = tau * N * 1e-6;
  const int K = steps / every;
  std::fill(out, out + (long)m * 4 * K, 0.);
#pragma omp parallel
  {
    Gas G(rs, b, f, c, nc, kind);
    const std::unique_ptr<Fast> Q(new Fast(G));
    Cheap C(par);
    auto drift = [&](const double *g, double *d) {
      for (int i = 0; i < N; i++) {
        const double q = sq(g[2 * i]) + sq(g[2 * i + 1]), h = 2 * dt / (1 + std::sqrt(1 + 2 * dt * q));
        d[2 * i] = h * g[2 * i];
        d[2 * i + 1] = h * g[2 * i + 1];
      }
    };
    auto cut = [&](double a) { return std::max(-ecut, std::min(ecut, a - eb)); };
#pragma omp for schedule(dynamic, 1)
    for (int s = 0; s < m; s++) {
      std::mt19937_64 r(seed + 7919L * s);
      std::normal_distribution<> nn;
      std::uniform_real_distribution<> un;
      double g0[H], q0, s0;
      const double e0 = C(G, x + (long)s * H, g0, q0, true), l0 = Q->value(x + (long)s * H, s0);
      for (int k = 0; k < copies; k++) {
        double X[H], g[H], y[H], z[H], d[H], d2[H], g2[H], w = 0, l = l0, e = e0, q2, sy;
        std::copy(x + (long)s * H, x + (long)(s + 1) * H, X);
        std::copy(g0, g0 + H, g);
        double *o = out + ((long)s * 4 + (2 * k >= copies)) * K, *oe = o + 2 * K;
        for (int it = 0; it < steps; it++) {
          double fwd = 0, back = 0;
          drift(g, d);
          for (int a = 0; a < H; a++) {
            z[a] = std::sqrt(dt) * nn(r);
            y[a] = X[a] + d[a] + z[a];
            fwd += z[a] * z[a];
          }
          const double ly = Q->value(y, sy), old = e;
          double p = 0;
          if (sy == s0) {  // moves across a zero are refused
            const double ey = C(G, y, g2, q2, true);
            drift(g2, d2);
            for (int a = 0; a < H; a++) back += sq(z[a] + d[a] + d2[a]);
            p = std::min(1., std::exp(2 * (ly - l) + (fwd - back) / (2 * dt)));
            if (!(p >= 0)) p = 0;
            if (un(r) < p) {
              std::copy(y, y + H, X);
              std::copy(g2, g2 + H, g);
              l = ly;
              e = ey;
            }
          }
          w -= conv * p * .5 * (cut(old) + cut(e));
          if ((it + 1) % every == 0) {
            o[(it + 1) / every - 1] += std::exp(w) * 2 / copies;
            oe[(it + 1) / every - 1] += cut(e) * 2 / copies;
          }
        }
      }
    }
  }
}
