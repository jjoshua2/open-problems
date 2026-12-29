// Direct |psi|^2 Metropolis (no flattening, unit weights) for a Hill-index check. Writes one local energy per sample.
// usage: direct lattice nu nd rs qJ qB qS qT q3 dL params samples seed out.bin
#include "vmc.hpp"
int main(int c, char** v) {
  Gas g;
  g.setup(v[1], atoi(v[2]), atoi(v[3]), atof(v[4]), atoi(v[5]), atoi(v[6]), atoi(v[7]), atoi(v[8]), atoi(v[9]), v[10]);
  V p;
  if (!load(v[11], g, p)) return 1;
  long M = atol(v[12]);
  VMC q(g, p, atoi(v[13]), 48);
  std::ofstream o(v[14], std::ios::binary);
  WF& f = *q.w[0];
  std::normal_distribution<D> gs; std::uniform_real_distribution<D> u;
  V y(q.N3); Out a; int s;
  for (auto& z : q.W[0]) z.l = f.value(&z.r[0], s);
  auto mv = [&](VMC::Wk& z) { for (int m = 0; m < q.nmv; m++) { for (int e = 0; e < q.N3; e++) y[e] = z.r[e] + q.step * gs(q.R[0]); D l = f.value(&y[0], s); if (std::log(u(q.R[0])) < 2 * (l - z.l)) { z.r = y; z.l = l; } } };
  for (int b = 0; b < 20; b++) for (auto& z : q.W[0]) mv(z);
  for (long i = 0; i < M; i += 48) for (auto& z : q.W[0]) { mv(z); f.full(&z.r[0], a, false, true); double row[2] = {a.el, 1.0}; o.write((char*)row, 16); }
}
