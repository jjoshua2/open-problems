// VMC with Newton steps. usage: train nu nd rs qJ qB qS qT q3 dL KL in out iters samples groups [damp] [seed] [final] [every]
#include "vmc.hpp"
int main(int c, char** v) {
  Gas g;
  g.setup(atoi(v[1]), atoi(v[2]), atof(v[3]), atoi(v[4]), atoi(v[5]), atoi(v[6]), atoi(v[7]), atoi(v[8]), atoi(v[9]), atoi(v[10]));
  v += 2;
  c -= 2;
  std::string in = v[9], outf = v[10];
  int iters = atoi(v[11]);
  long M = atol(v[12]);
  std::string mask = std::string(",") + v[13] + ",";
  D damp = c > 14 ? atof(v[14]) : 1;
  int seed = c > 15 ? atoi(v[15]) : 1;
  long MF = c > 16 ? atol(v[16]) : 4 * M;
  int every = c > 17 ? atoi(v[17]) : 3;
  V p(g.np, 0.0);
  if (in != "-" && !load(in, g, p)) {
    printf("no parameter file\n");
    return 1;
  }
  std::vector<int> act;
  for (auto& G : g.gr) {
    bool on = mask.find("," + G.name + ",") != std::string::npos;
    if (!on) continue;
    int T = g.n[1] ? G.types : 1;
    for (int i = 0; i < T * G.stars; i++) act.push_back(G.off + i);
  }
  int na = act.size();
  VMC q(g, p, seed);
  D fl = .8 * gap(g), mu = .02 * gap(g);
  if (c > 18) mu = atof(v[18]) * gap(g);
  V Kb, Sb;
  D wb = 0;
  printf("%d parameters\n", na);
  for (int it = 0; it <= iters; it++) {
    auto t0 = std::chrono::steady_clock::now();
    bool last = it == iters;
    if (it) q.renew(2, 20);
    Res r = q.run(last ? MF : M, act, !last, every);
    D pg = 0, d2 = 0, sc = 1;
    int low = 0, used = 0;
    if (!last) {
      D keep = it < 2 ? 0 : .7;
      if (Kb.empty()) Kb.assign((size_t)na * na, 0.0), Sb = Kb;
      D nw = keep * wb + 1;
      for (size_t i = 0; i < Kb.size(); i++) {
        Kb[i] = (keep * wb * Kb[i] + r.K[i]) / nw;
        Sb[i] = (keep * wb * Sb[i] + r.S[i]) / nw;
      }
      wb = nw;
      V K2 = Kb;
      ridge(na, K2, Sb, mu);
      Modes m(na, K2, Sb, fl);
      low = m.low;
      V x = m.solve(r.cov, &pg, &used);
      pg /= g.N;
      for (int i = 0; i < na; i++)
        for (int j = 0; j < na; j++) d2 += x[i] * x[j] * r.S[(size_t)i * na + j];
      sc = damp;
      if (sc * sc * d2 > .5) sc = std::sqrt(.5 / d2);
      for (int i = 0; i < na; i++) q.p[act[i]] += sc * x[i];
      save(outf, g, q.p, v[13]);
    }
    printf("%3d E %.7f +- %.7f var/N %.5f acc %.2f step %.3f neg %.4f spread %.3f | step2 %.4f x%.2f gain %.6f low %d used %d  %.1fs%s\n", it, r.E,
           r.err, r.var, r.acc, q.step, r.neg, r.spread, d2, sc, pg, low, used,
           std::chrono::duration<D>(std::chrono::steady_clock::now() - t0).count(), last ? " final" : "");
    fflush(stdout);
  }
}
