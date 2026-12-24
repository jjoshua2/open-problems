// overlaps S, curvatures K and forces cov(O,E) of the named groups in a state, for analysis. usage: matrices lattice nu nd rs qJ qB qS qT q3 dL state out samples groups [seed]
#include "vmc.hpp"
int main(int c, char** v) {
  Gas g;
  g.setup(v[1], atoi(v[2]), atoi(v[3]), atof(v[4]), atoi(v[5]), atoi(v[6]), atoi(v[7]), atoi(v[8]), atoi(v[9]), atof(v[10]));
  V p;
  if (!load(v[11], g, p)) return 1;
  std::string mask = std::string(",") + v[14] + ",";
  std::vector<int> act;
  std::vector<std::string> nm;
  for (auto& G : g.gr) {
    if (mask.find("," + G.name + ",") == std::string::npos) continue;
    if (G.name[0] == '3') {
      int m = 0;
      for (int a = 0; a < g.nf; a++)
        for (int b = a; b < g.nf; b++, m++) {
          act.push_back(G.off + m);
          nm.push_back(G.name + " " + std::to_string(a / g.s3 * 100 + a % g.s3) + " " + std::to_string(b / g.s3 * 100 + b % g.s3));
        }
    } else {
      int T = g.n[1] ? G.types : 1;
      for (int k = 0; k < T * G.stars; k++) {
        act.push_back(G.off + k);
        nm.push_back(G.name + " " + std::to_string(k / G.stars) + " " + std::to_string(k % G.stars));
      }
    }
  }
  int m = act.size();
  VMC q(g, p, c > 15 ? atoi(v[15]) : 7);
  Res r = q.run(atol(v[13]), act, true, 1);
  printf("E %.7f +- %.7f, %d numbers\n", r.E, r.err, m);
  std::string f = v[12];
  {
    std::ofstream o(f + ".txt");
    for (int i = 0; i < m; i++) o << nm[i] << " " << p[act[i]] << "\n";
  }
  FILE* o = fopen((f + ".bin").c_str(), "wb");
  for (int z = 0; z < 2; z++) fwrite(&r.Sh[z][0], 8, (size_t)m * m, o);
  for (int z = 0; z < 2; z++) fwrite(&r.Kh[z][0], 8, (size_t)m * m, o);
  for (auto& b : r.cov) fwrite(&b[0], 8, m, o);
  fclose(o);
}
