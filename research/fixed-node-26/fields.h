// Collective coordinates Q_a and their force fields v_a = grad Q_a.  Order: Gaussian pair sums, widths .6 1 1.7 (same,
// anti) 0-5; shells |rho_q|^2/N, charge 6-8, spin 9-12; Coulomb pair energy rounded at .5 13; log of the smooth factor
// 14; log|det| 15 (its field faded by 1/(1+|v|^2/c)).
constexpr int NQ = 16;
extern "C" void fields(double rs, const double *b, const double *f, const double *c, int nc, int kind, int m,
                       const double *x, double cut, double *q, double *v) {
#pragma omp parallel
  {
    Gas G(rs, b, f, c, nc, kind);
    static const double wd[3] = {.6, 1., 1.7};
#pragma omp for schedule(dynamic, 8)
    for (int s = 0; s < m; s++) {
      const double *X = x + s * H;
      double *Q = q + s * NQ, *V = v + (long)s * NQ * H;
      std::fill(Q, Q + NQ, 0.);
      std::fill(V, V + NQ * H, 0.);
      auto add = [&](int a, int i, int j, double f0, double f1, const P2 &t) {
        Q[a] += f0;
        double u = f1 * t.a, w = f1 * t.b;
        double *W = V + a * H;
        W[2 * i] += u;
        W[2 * i + 1] += w;
        W[2 * j] -= u;
        W[2 * j + 1] -= w;
      };
      for (int i = 0; i < N; i++)
        for (int j = 0; j < i; j++) {
          P2 z[2], t = Gas::periodic_t(G.k, X[2 * i] - X[2 * j], X[2 * i + 1] - X[2 * j + 1], z);
          int an = (i < U) != (j < U);
          for (int l = 0; l < 3; l++) {
            double be = -1 / sq(wd[l]), e = std::exp(be * t.v);
            add(2 * l + an, i, j, e, be * e, t);
          }
          double e = 1 / std::sqrt(t.v + .25);
          add(13, i, j, e, -.5 * e * e * e, t);
        }
      int idx = -1, prev = 0;
      for (auto &w : G.w) {
        if (w.m != prev) {
          prev = w.m;
          idx++;
        }
        if (idx > 3) break;
        double C = 0, S = 0, Cs = 0, Ss = 0, co[N], si[N];
        for (int i = 0; i < N; i++) {
          double t = w.kx * X[2 * i] + w.ky * X[2 * i + 1], g = i < U ? 1 : -1;
          co[i] = std::cos(t);
          si[i] = std::sin(t);
          C += co[i];
          S += si[i];
          Cs += g * co[i];
          Ss += g * si[i];
        }
        for (int e = 0; e < 2; e++) {
          if (!e && idx > 2) continue;
          int a = e ? 9 + idx : 6 + idx;
          double A = e ? Cs : C, B = e ? Ss : S;
          Q[a] += (A * A + B * B) / N;
          for (int i = 0; i < N; i++) {
            double g = e && i >= U ? -1 : 1, z = 2. / N * g * (-A * si[i] + B * co[i]);
            V[a * H + 2 * i] += z * w.kx;
            V[a * H + 2 * i + 1] += z * w.ky;
          }
        }
      }
      F J, L;
      double sg;
      G.split(X, J, L, sg);
      Q[14] = J.v;
      std::copy(J.g, J.g + H, V + 14 * H);
      double g2 = dot(L.g, L.g), r = 1 / (1 + g2 / cut);
      Q[15] = L.v;
      for (int i = 0; i < H; i++) V[15 * H + i] = L.g[i] * r;
    }
  }
}
