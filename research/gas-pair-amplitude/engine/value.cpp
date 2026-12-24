// ln|psi| and local energy at given positions (units of rs). usage: value lattice nu nd rs qJ qB qS qT q3 dL params < positions
#include "full.hpp"
#include "load.hpp"
#include <iostream>
int main(int c, char** v) {
  Gas g;
  g.setup(v[1], atoi(v[2]), atoi(v[3]), atof(v[4]), atoi(v[5]), atoi(v[6]), atoi(v[7]), atoi(v[8]), atoi(v[9]), atof(v[10]));
  v += 2;
  c -= 2;
  V p;
  if (!load(v[9], g, p)) return 1;
  WF w(g);
  w.setp(&p[0]);
  V r(3 * g.N);
  Out o;
  while (true) {
    for (D& x : r)
      if (!(std::cin >> x)) return 0;
    w.full(&r[0], o, false, true);
    printf("%.15g %d %.15g %.15g\n", o.ln, o.sign, o.el, o.P);
  }
}
