// batch kernels of the pair-motion state for the verifier's evaluate(): Metropolis walk and local energies (positions in bohr)
#include "full.hpp"
#include "load.hpp"
#include <omp.h>
static Gas* g;
static V p;
static std::vector<WF*> w;
extern "C" {
int init(const char* lat, int nu, int nd, double rs, const int* q, const char* dL, const char* f) {
  g = new Gas;
  g->setup(lat, nu, nd, rs, q[0], q[1], q[2], q[3], q[4], dL);
  if (!load(f, *g, p)) return 1;
  for (int t = 0; t < omp_get_max_threads(); t++) {
    w.push_back(new WF(*g));
    w.back()->setp(&p[0]);
  }
  return 0;
}
// mode 0: all electrons move, 1: one electron moves. la: ln|psi| of the end points, a: accepted fraction
void metro(int n, double* x, double* la, int k, double step, int mode, uint64_t seed, double* a) {
  int N = g->N, N3 = 3 * N;
  double L = g->L;
#pragma omp parallel for schedule(dynamic)
  for (int c = 0; c < n; c++) {
    WF& f = *w[omp_get_thread_num()];
    std::seed_seq sq{(uint32_t)seed, (uint32_t)(seed >> 32), (uint32_t)c};
    std::mt19937_64 R(sq);
    std::normal_distribution<double> gs;
    std::uniform_real_distribution<double> u;
    V r(N3), y;
    for (int e = 0; e < N3; e++) r[e] = x[(size_t)c * N3 + e] / g->rs;
    int s, ok = 0;
    double l = f.value(&r[0], s), h = step / g->rs;
    for (int m = 0; m < k; m++) {
      y = r;
      int i0 = 0, i1 = N3;
      if (mode) i0 = 3 * std::min(N - 1, int(u(R) * N)), i1 = i0 + 3;
      for (int e = i0; e < i1; e++) {
        y[e] += h * gs(R);
        y[e] -= L * std::floor(y[e] / L);
      }
      double ln = f.value(&y[0], s);
      if (std::log(u(R)) < 2 * (ln - l)) r = y, l = ln, ok++;
    }
    for (int e = 0; e < N3; e++) x[(size_t)c * N3 + e] = r[e] * g->rs;
    la[c] = l;
    a[c] = double(ok) / k;
  }
}
// per configuration: total energy, -lap psi/(2 psi), |grad ln psi|^2/2 (Ha, whole cell), ln|psi|
void measure(int n, const double* x, double* o) {
  int N3 = 3 * g->N;
#pragma omp parallel for schedule(dynamic)
  for (int c = 0; c < n; c++) {
    V r(N3);
    for (int e = 0; e < N3; e++) r[e] = x[(size_t)c * N3 + e] / g->rs;
    Out z;
    w[omp_get_thread_num()]->full(&r[0], z, false, true);
    double g2 = 0;
    for (double t : z.grad) g2 += t * t;
    o[4 * c] = z.el;
    o[4 * c + 1] = z.el - g->potential(&r[0]) / g->rs;
    o[4 * c + 2] = .5 * g2 / g->rs / g->rs;
    o[4 * c + 3] = z.ln;
  }
}
}
