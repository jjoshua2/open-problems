// Writes samples to a file, for checks of the verifier's state against this engine: positions (units of rs), local energy (Ha), weight, ln|psi| and sign.
// usage: dump lattice nu nd rs qJ qB qS qT q3 dL params samples seed out.bin
#include "vmc.hpp"
int main(int c, char** v) {
  Gas g;
  g.setup(v[1], atoi(v[2]), atoi(v[3]), atof(v[4]), atoi(v[5]), atoi(v[6]), atoi(v[7]), atoi(v[8]), atoi(v[9]), atof(v[10]));
  V p;
  if (!load(v[11], g, p)) return 1;
  long left = atol(v[12]);
  VMC q(g, p, atoi(v[13]));
  std::ofstream o(v[14], std::ios::binary);
  Out a;
  while (left > 0)
    for (int t = 0; t < q.nt; t++)
      for (auto& z : q.W[t]) {
        if (left-- <= 0) return 0;
        q.moves(t, z, q.nmv);
        q.w[t]->full(&z.r[0], a, false, true);
        D rest[4] = {a.el, std::exp(-2 * z.lg), a.ln, (D)a.sign};
        o.write((char*)&z.r[0], 8 * q.N3);
        o.write((char*)rest, 32);
      }
}
