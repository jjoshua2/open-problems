// weight of the state without the factor (1+P) in the trained one: c0^2 = <1/(1+P)>^2 / <1/(1+P)^2>. A linear factor is not size-consistent:
// what it loses is about (1 - c0^2) of its gain. usage: norm nu nd rs qJ qB qS qT q3 dL KL params samples [seed]
#include "vmc.hpp"
int main(int c, char** v) {
  Gas g;
  g.setup(atoi(v[1]), atoi(v[2]), atof(v[3]), atoi(v[4]), atoi(v[5]), atoi(v[6]), atoi(v[7]), atoi(v[8]), atoi(v[9]), atoi(v[10]));
  V p;
  if (!load(v[11], g, p)) return 1;
  VMC q(g, p, c > 13 ? atoi(v[13]) : 5);
  long M = atol(v[12]), per = std::max(1L, M / q.nt / q.nwt);
  D n = 0, a = 0, b = 0, l = 0, l2 = 0, m = 0;
#pragma omp parallel reduction(+ : n, a, b, l, l2, m)
  {
    int t = omp_get_thread_num();
    for (auto& k : q.W[t])
      for (long i = 0; i < per; i++) {
        q.moves(t, k, 6);
        int s;
        q.w[t]->value(&k.r[0], s);
        D w = std::exp(-2 * q.w[t]->lg), P = q.w[t]->P, z = 1 / (1 + P);
        n += w;
        a += w * z;
        b += w * z * z;
        l += w * q.w[t]->PL * z;
        l2 += w * std::pow(q.w[t]->PL * z, 2);
        m += w * P * z;
      }
  }
  a /= n;
  b /= n;
  printf("%s: weight outside the state without (1+P): %.4f; mean of 1/(1+P) %.4f; norm of the lifts <(PL/(1+P))^2> %.4f\n", v[11], 1 - a * a / b, a,
         l2 / n);
}
