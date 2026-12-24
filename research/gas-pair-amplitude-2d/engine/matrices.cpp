// overlaps S, curvatures K and forces cov(O,E) of changes of a state, for analysis. usage: matrices lattice nu nd rs qJ qB qS qT q3 dL state out samples groups [seed] [every]
// groups: names of terms, as U,Y,S,T,3v,3a,L, or @file with collective changes. out.bin: S, K of the two halves of the walkers, then cov(O,E) of 16 blocks of walkers
#include "vmc.hpp"
int main(int c, char** v) {
  Gas g;
  g.setup(v[1], atoi(v[2]), atoi(v[3]), atof(v[4]), atoi(v[5]), atoi(v[6]), atoi(v[7]), atoi(v[8]), atoi(v[9]), atof(v[10]));
  V p;
  if (!load(v[11], g, p)) return 1;
  std::vector<std::string> nm;
  std::vector<Mode> act = choose(v[14], g, nm);
  int m = act.size();
  VMC q(g, p, c > 15 ? atoi(v[15]) : 7);
  Res r = q.run(atol(v[13]), act, true, c > 16 ? atoi(v[16]) : 1);
  printf("E %.7f +- %.7f, %d numbers\n", r.E, r.err, m);
  std::string f = v[12];
  {
    std::ofstream o(f + ".txt");
    o.precision(10);
    o << "# E " << r.E << " " << r.err << " var/N " << r.var << " samples " << r.n << "\n";
    for (int i = 0; i < m; i++) o << nm[i] << (v[14][0] != '@' ? " " + std::to_string(p[act[i][0].first]) : "") << "\n";
  }
  FILE* o = fopen((f + ".bin").c_str(), "wb");
  for (int z = 0; z < 2; z++) fwrite(&r.Sh[z][0], 8, (size_t)m * m, o);
  for (int z = 0; z < 2; z++) fwrite(&r.Kh[z][0], 8, (size_t)m * m, o);
  for (auto& b : r.cov) fwrite(&b[0], 8, m, o);
  fclose(o);
}
