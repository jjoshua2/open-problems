// Does the state hide weight where all electrons crowd together? Chains start inside a box of edge s L and run freely.
// usage: crowd lattice nu nd rs qJ qB qS qT q3 dL params [moves] [edges s, default 1 .5 .35 .2 .1]
#include "vmc.hpp"
int main(int c, char** v) {
  Gas g;
  g.setup(v[1], atoi(v[2]), atoi(v[3]), atof(v[4]), atoi(v[5]), atoi(v[6]), atoi(v[7]), atoi(v[8]), atoi(v[9]), atof(v[10]));
  V p;
  if (!load(v[11], g, p)) return 1;
  int M = c > 12 ? atoi(v[12]) : 3000;
  WF f(g);
  f.setp(&p[0]);
  V starts;
  for (int i = 13; i < c; i++) starts.push_back(atof(v[i]));
  if (starts.empty()) starts = {1.0, 0.5, 0.35, 0.2, 0.1};
  for (D s : starts) {
    std::mt19937_64 R(5);
    std::normal_distribution<D> n;
    std::uniform_real_distribution<D> u;
    printf("start in %.2f L: ln psi^2 at moves 0, %d, .., %d:", s, M / 6, M);
    D size = 0;
    for (int w = 0; w < 1; w++) {
      V r(3 * g.N), q;
      for (D& x : r) x = s * g.L * (u(R) - .5);
      int sg;
      D l = f.value(&r[0], sg), st = .05 * s;
      int a = 0, k = 0;
      printf(" %.0f", 2 * l);
      for (int m = 1; m <= M; m++) {
        q = r;
        for (D& x : q) x += st * n(R);
        D l2 = f.value(&q[0], sg);
        k++;
        if (std::log(u(R)) < 2 * (l2 - l)) {
          r = q;
          l = l2;
          a++;
        }
        if (m % 50 == 0) {
          st *= a > 25 ? 1.2 : a < 18 ? .8 : 1;
          a = 0;
        }
        if (m % (M / 6) == 0) printf(" %.0f", 2 * l);
      }
      for (int i = 0; i < g.N; i++)
        for (int j = 0; j < i; j++) {
          D d[3], z = 0;
          for (int e = 0; e < 3; e++) d[e] = r[3 * i + e] - r[3 * j + e];
          g.mic(d);
          for (int e = 0; e < 3; e++) z += d[e] * d[e];
          size += std::sqrt(z);
        }
    }
    printf("  mean distance at the end %.3f L\n", size / (g.N * (g.N - 1) / 2) / g.L);
    fflush(stdout);
  }
}
