// energy difference of two states with low noise. usage: pairdiff lattice nu nd rs qJ qB qS qT q3 dL state0 state1 samples [seed] [walkers per thread]
// Samples come from |psi0|^2 + |psi1|^2, so no zero of one state can make the other one's weight run away. With d = psi1 - psi0:
// E1 - E0 = [2 <d|H-E0|psi0> + <d|H-E0|d>] / <psi1|psi1>, which has no noise of first order in the change of the local energy
#include "vmc.hpp"
int main(int c, char** v) {
  Gas g;
  g.setup(v[1], atoi(v[2]), atoi(v[3]), atof(v[4]), atoi(v[5]), atoi(v[6]), atoi(v[7]), atoi(v[8]), atoi(v[9]), atof(v[10]));
  V p[2];
  if (!load(v[11], g, p[0]) || !load(v[12], g, p[1])) return 1;
  long M = atol(v[13]);
  int seed = c > 14 ? atoi(v[14]) : 5, nw = c > 15 ? atoi(v[15]) : 16, nt = omp_get_max_threads(), N3 = 3 * g.N, nm = std::max(12, 2 * g.N / 3), warm = g.N > 20 ? 900 : 700;
  long per = std::max(1L, M / nt / nw);
  auto t0 = std::chrono::steady_clock::now();
  D shift = 0, sum = 0;                     // brings psi1 to about the same norm as psi0, otherwise one of the two gets no samples
  std::vector<std::array<D, 6>> R(nt * nw); // per walker: sums of u0^2 E0, u0^2, (u1-u0)(u0 E0+u1 E1), u1^2-u0^2, u1^2, u0 u1
#pragma omp parallel
  {
    int t = omp_get_thread_num();
    WF f0(g), f1(g);
    f0.setp(&p[0][0]);
    f1.setp(&p[1][0]);
    std::mt19937_64 G(7000003ull * seed + t);
    std::normal_distribution<D> gs;
    std::uniform_real_distribution<D> u;
    V r(N3), q(N3);
    D step = .8 / std::sqrt((D)N3), ratio = 0;
    auto lng = [&](const D* x) {
      int s;
      D a = f0.value(x, s), b = f1.value(x, s) + shift, m = std::max(a, b);
      ratio = a - b;
      return 2 * m + std::log(std::exp(2 * (a - m)) + std::exp(2 * (b - m)));
    };
    Out a, b;
    D l;
    auto moves = [&](int n) {
      int acc = 0;
      for (int m = 0; m < n; m++) {
        for (int e = 0; e < N3; e++) q[e] = r[e] + (e % 3 < g.dim ? step * gs(G) : 0);
        D z = lng(&q[0]);
        if (std::log(u(G)) < z - l) {
          l = z;
          r = q;
          acc++;
        }
      }
      return (D)acc / n;
    };
    auto start = [&] {
      for (int e = 0; e < N3; e++) r[e] = e % 3 < g.dim ? g.L * u(G) : 0;
      l = lng(&r[0]);
      for (int m = 0; m < warm / 30; m++) step *= std::min(1.5, std::max(.6, std::sqrt(moves(30) / .45)));
    };
    start();
    D mean = 0;
    for (int m = 0; m < 20; m++) {
      moves(nm / 2);
      lng(&r[0]);
      mean += ratio / 20;
    }
#pragma omp critical
    sum += mean / nt;
#pragma omp barrier
#pragma omp single
    shift = sum;
    for (int k = 0; k < nw; k++) {
      start();
      std::array<D, 6> S{};
      for (long i = 0; i < per; i++) {
        moves(nm);
        f0.full(&r[0], a, false, true);
        f1.full(&r[0], b, false, true);
        b.ln += shift;
        D m = std::max(a.ln, b.ln), x = a.sign * std::exp(a.ln - m), y = b.sign * std::exp(b.ln - m), n = x * x + y * y;
        S[0] += x * x * a.el / n;
        S[1] += x * x / n;
        S[2] += (y - x) * (x * a.el + y * b.el) / n;
        S[3] += (y * y - x * x) / n;
        S[4] += y * y / n;
        S[5] += x * y / n;
      }
      R[t * nw + k] = S;
    }
  }
  int n = R.size();
  auto val = [&](int out) {
    std::array<D, 6> S{};
    for (int k = 0; k < n; k++)
      if (k != out)
        for (int j = 0; j < 6; j++) S[j] += R[k][j];
    return std::array<D, 3>{(S[2] - S[0] / S[1] * S[3]) / S[4] / g.N, S[0] / S[1] / g.N, 1 - S[5] * S[5] / S[1] / S[4]};
  };
  auto a = val(-1);
  D e = 0, e2 = 0;
  for (int k = 0; k < n; k++) {
    auto b = val(k);
    e += (b[0] - a[0]) * (b[0] - a[0]);
    e2 += (b[1] - a[1]) * (b[1] - a[1]);
  }
  D j = (n - 1.) / n;
  printf("E1-E0 %.1f +- %.1f uHa/e, E0 %.7f +- %.7f, 1-overlap^2 %.4f, %ld samples, %.0f s\n", a[0] * 1e6, std::sqrt(j * e) * 1e6, a[1], std::sqrt(j * e2), a[2], per * n, std::chrono::duration<D>(std::chrono::steady_clock::now() - t0).count());
}
