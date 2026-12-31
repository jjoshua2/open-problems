#include "full.hpp"
#include <chrono>
// analytic derivatives against finite differences; timing. usage: test lattice nup ndn rs seed lifts [big] [nocap], lifts: "4" or "4,3" (unlike and like spins)
int main(int c, char** v) {
  std::string lat = v[1];
  v++;
  c--;
  int nu = atoi(v[1]), nd = atoi(v[2]);
  D rs = atof(v[3]);
  const char* dL = v[5];
  bool big = c > 6;
  Gas g;
  if (big) g.setup(lat, nu, nd, rs, 24, 24, 6, 6, 3, dL);
  else g.setup(lat, nu, nd, rs, 8, 6, 5, 5, 3, dL);
  WF w(g);
  std::mt19937_64 R(atoi(v[4]));
  std::normal_distribution<D> n;
  std::uniform_real_distribution<D> u;
  V p(g.np);
  for (D& x : p) x = 0.05 * n(R);
  for (int i = g.off("3v"); i < g.off("L"); i++) p[i] *= 0.3;
  for (int i = g.off("L"); i < g.np; i++) p[i] *= .5;
  for (int i = g.off("3r"); i < g.np; i++) p[i] *= .3;
  p[g.off("3c")] = c > 7 ? 0 : .02;  // eighth argument: no cap on the three-electron terms
  w.setp(&p[0]);
  V r(3 * g.N);
  for (D& x : r) x = g.L * u(R);
  Out o, z;
  int s;
  D v0 = w.value(&r[0], s);
  w.raw(&r[0], o, true, true);
  w.raw(&r[0], z, true, false);
  D a = 0, b = 0;
  for (size_t e = 0; e < r.size(); e++) a = std::max(a, std::fabs(z.grad[e] - o.grad[e]));
  for (int k = 0; k < g.np; k++) b = std::max(b, std::fabs(z.O[k] - o.O[k]));
  printf("np %d lifts %zu  value %.10f P %.4f of lifts %.4f | short form %.0e %.0e\n", g.np, g.lifts.size(), v0, o.P, w.PL, a, b);
  D h = 1e-4, m = 0, lap = 0;
  for (size_t e = 0; e < r.size(); e++) {
    V q = r;
    q[e] += h;
    D a = w.value(&q[0], s);
    q[e] -= 2 * h;
    D b = w.value(&q[0], s);
    m = std::max(m, std::fabs((a - b) / 2 / h - o.grad[e]));
  }
  h = 1e-3;
  for (size_t e = 0; e < r.size(); e++) {
    D f[5];
    for (int k = -2; k <= 2; k++) {
      V q = r;
      q[e] += k * h;
      f[k + 2] = k ? w.value(&q[0], s) : v0;
    }
    lap += (-f[0] + 16 * f[1] - 30 * f[2] + 16 * f[3] - f[4]) / 12 / h / h;
  }
  printf("grad err %.2e  lap %.6f %.6f\n", m, lap, o.lap);
  for (auto& G : g.gr) {
    m = 0;
    for (int i = 0; i < G.types * G.stars; i++) {
      V q = p;
      D e = 1e-5;
      q[G.off + i] += e;
      w.setp(&q[0]);
      D a = w.value(&r[0], s);
      q[G.off + i] -= 2 * e;
      w.setp(&q[0]);
      D b = w.value(&r[0], s);
      m = std::max(m, std::fabs((a - b) / 2 / e - o.O[G.off + i]));
    }
    printf("%s %.0e  ", G.name.c_str(), m);
  }
  printf("\n");
  w.setp(&p[0]);
  auto t0 = std::chrono::steady_clock::now();
  int M = 300;
  D q = 0;
  for (int i = 0; i < M; i++) {
    r[i % r.size()] += 0.01;
    q += w.value(&r[0], s);
  }
  auto t1 = std::chrono::steady_clock::now();
  int M2 = g.N > 20 ? 20 : 200;
  for (int i = 0; i < M2; i++) {
    r[i % r.size()] += 0.01;
    w.raw(&r[0], o, true, true);
    q += o.el;
  }
  auto t2 = std::chrono::steady_clock::now();
  for (int i = 0; i < M2; i++) {
    r[i % r.size()] += 0.01;
    w.raw(&r[0], o, true, false);
    q += o.ln;
  }
  auto t3 = std::chrono::steady_clock::now();
  printf("value %.0f us, full %.0f us, without Laplacian %.0f us (%g)\n", std::chrono::duration<D>(t1 - t0).count() / M * 1e6,
         std::chrono::duration<D>(t2 - t1).count() / M2 * 1e6, std::chrono::duration<D>(t3 - t2).count() / M2 * 1e6, q);
}
