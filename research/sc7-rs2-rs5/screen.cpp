// Checkpointed screen sampler on the pair-amplitude engine. One line per sample: walker, local energy (Ha total), weight.
// Saves walkers, RNGs and step after every block, so a killed run resumes.
// usage: screen lattice nu nd rs qJ qB qS qT q3 dL params samples seed out
#include "vmc.hpp"
int main(int c, char** v) {
  Gas g;
  g.setup(v[1], atoi(v[2]), atoi(v[3]), atof(v[4]), atoi(v[5]), atoi(v[6]), atoi(v[7]), atoi(v[8]), atoi(v[9]), v[10]);
  V p;
  if (!load(v[11], g, p)) return 1;
  long M = atol(v[12]);
  std::string out = v[14], ck = out + ".ckpt";
  VMC q(g, p, atoi(v[13]), 48);
  long done = 0;
  std::ifstream in(ck);
  if (in) {
    in >> done >> q.step >> q.R[0];
    for (auto& z : q.W[0]) for (D& x : z.r) in >> x;
  }
  // drop rows written after the last checkpoint
  std::string data = out + ".bin";
  {
    std::ifstream d(data, std::ios::binary | std::ios::ate);
    long have = d ? (long)d.tellg() / 16 : 0;
    if (have < done) return 2;
    std::vector<char> buf(done * 16);
    d.seekg(0); d.read(buf.data(), buf.size()); d.close();
    std::ofstream o(data, std::ios::binary | std::ios::trunc); o.write(buf.data(), buf.size());
  }
  std::ofstream o(data, std::ios::binary | std::ios::app);
  Out a;
  for (auto& z : q.W[0]) { int s; z.l = q.w[0]->value(&z.r[0], s); z.lg = q.w[0]->lg; }
  while (done < M) {
    for (int b = 0; b < 100 && done < M; b++)
      for (auto& z : q.W[0]) {
        q.moves(0, z, q.nmv);
        q.w[0]->full(&z.r[0], a, false, true);
        double row[2] = {a.el, std::exp(-2 * z.lg)};
        o.write((char*)row, 16);
        done++;
      }
    o.flush();
    std::ofstream k(ck + ".tmp");
    k.precision(17);
    k << done << " " << q.step << " " << q.R[0] << "\n";
    for (auto& z : q.W[0]) { for (D x : z.r) k << x << " "; k << "\n"; }
    k.close();
    rename((ck + ".tmp").c_str(), ck.c_str());
  }
}
