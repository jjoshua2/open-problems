// energy of a state. usage: energy nu nd rs qJ qB qS qT q3 dL KL params samples [seed]
#include "vmc.hpp"
int main(int c, char** v) {
  Gas g;
  g.setup(atoi(v[1]), atoi(v[2]), atof(v[3]), atoi(v[4]), atoi(v[5]), atoi(v[6]), atoi(v[7]), atoi(v[8]), atoi(v[9]), atoi(v[10]));
  v += 2;
  c -= 2;
  V p;
  if (!load(v[9], g, p)) return 1;
  VMC q(g, p, c > 11 ? atoi(v[11]) : 11);
  std::vector<int> none;
  Res r = q.run(atol(v[10]), none, false);
  printf("%s E %.7f +- %.7f var/N %.5f spread %.3f\n", v[9], r.E, r.err, r.var, r.spread);
}
