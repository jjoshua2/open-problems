// energy along the way from one parameter file to another. usage: line lattice nu nd rs qJ qB qS qT q3 dL from to samples "s1 s2 .." [groups] [seed]
#include "vmc.hpp"
#include <sstream>
int main(int c, char** v) {
  Gas g;
  g.setup(v[1], atoi(v[2]), atoi(v[3]), atof(v[4]), atoi(v[5]), atoi(v[6]), atoi(v[7]), atoi(v[8]), atoi(v[9]), atof(v[10]));
  V p, p1;
  if (!load(v[11], g, p) || !load(v[12], g, p1)) return 1;
  long M = atol(v[13]);
  V s;
  std::istringstream i(v[14]);
  D x;
  while (i >> x) s.push_back(x);
  std::string mask = c > 15 ? std::string(",") + v[15] + "," : "";
  for (auto& G : g.gr) {
    bool on = mask.empty() || mask.find("," + G.name + ",") != std::string::npos;
    int T = g.n[1] ? G.types : 1;
    if (!on)
      for (int k = 0; k < T * G.stars; k++) p1[G.off + k] = p[G.off + k];
  }
  for (size_t k = 0; k < p.size(); k++) p1[k] -= p[k];
  VMC q(g, p, c > 16 ? atoi(v[16]) : 5);
  auto t0 = std::chrono::steady_clock::now();
  auto L = q.line(p1, s, M);
  for (size_t k = 0; k < s.size(); k++)
    printf("s %.3f  E(s)-E(0) %.1f +- %.1f uHa/e, 1-overlap^2 %.4f, <d|H-E|d> %.1f\n", s[k], L.dE[k] * 1e6, L.err[k] * 1e6, L.ov[k], L.dd[k] * 1e6);
  printf("%.0f s\n", std::chrono::duration<D>(std::chrono::steady_clock::now() - t0).count());
}
