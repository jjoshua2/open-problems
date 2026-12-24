// VMC with Newton steps. usage: train lattice nu nd rs qJ qB qS qT q3 dL in out iters samples groups [damp] [seed] [final] [every] [ridge] [step limit]
// groups: names of terms, as U,Y,S,T,3v,3a,L, all their numbers are trained; or @file with collective changes (theory/modes.py), one number each
#include "vmc.hpp"
// natural size of a step in each number: a share of the largest value among the star and its two neighbours (0: no limit, for terms that start at zero)
static V scale(const Gas& g, const V& p, D f) {
  V e(g.np, 0.0);
  for (auto& G : g.gr) {
    if (G.name[0] == '3') continue;
    int T = g.n[1] ? G.types : 1;
    for (int t = 0; t < T; t++)
      for (int s = 0; s < G.stars; s++) {
        D m = 0;
        for (int z = std::max(0, s - 1); z <= std::min(G.stars - 1, s + 1); z++) m = std::max(m, std::fabs(p[G.off + t * G.stars + z]));
        e[G.off + t * G.stars + s] = f * m;
      }
  }
  return e;
}
int main(int c, char** v) {
  Gas g;
  g.setup(v[1], atoi(v[2]), atoi(v[3]), atof(v[4]), atoi(v[5]), atoi(v[6]), atoi(v[7]), atoi(v[8]), atoi(v[9]), atof(v[10]));
  v += 2;
  c -= 2;
  std::string in = v[9], outf = v[10];
  int iters = atoi(v[11]);
  long M = atol(v[12]);
  std::string mask = v[13];
  D damp = c > 14 ? atof(v[14]) : 1;
  int seed = c > 15 ? atoi(v[15]) : 1;
  long MF = c > 16 ? atol(v[16]) : 4 * M;
  int every = c > 17 ? atoi(v[17]) : 3;
  V p(g.np, 0.0);
  if (in != "-" && !load(in, g, p)) {
    printf("no parameter file\n");
    return 1;
  }
  bool few = mask[0] == '@';
  std::vector<std::string> names;
  std::vector<Mode> act = choose(mask, g, names);
  int na = act.size();
  VMC q(g, p, seed);
  D fl = .8 * gap(g), mu = .02 * gap(g);
  if (c > 18) mu = atof(v[18]) * gap(g);
  D tau = c > 19 ? atof(v[19]) : 10;
  V Kb[2], Sb[2];
  D wb = 0;
  printf("%d parameters\n", na);
  for (int it = 0; it <= iters; it++) {
    auto t0 = std::chrono::steady_clock::now();
    bool last = it == iters;
    if (it) q.renew(2, 20);
    Res r = q.run(last ? MF : M, act, !last, every);
    D d2 = 0, sc = 1;
    Checked z;
    if (!last) {
      D keep = it < 2 ? 0 : .7, nw = keep * wb + 1;
      for (int h = 0; h < 2; h++) {
        if (Kb[h].empty()) Kb[h].assign((size_t)na * na, 0.0), Sb[h] = Kb[h];
        for (size_t i = 0; i < Kb[h].size(); i++) {
          Kb[h][i] = (keep * wb * Kb[h][i] + r.Kh[h][i]) / nw;
          Sb[h][i] = (keep * wb * Sb[h][i] + r.Sh[h][i]) / nw;
        }
      }
      wb = nw;
      V e = scale(g, q.p, .25);
      D lim = tau * r.var * g.N / M / gap(g);
      z = checked(na, Kb, Sb, r.cov, fl, [&](V& K, const V& S) {
        ridge(na, K, S, mu);
        if (tau > 0)
          for (int i = 0; i < na; i++) {
            D size = few ? .25 : e[act[i][0].first];
            if (size > 0) K[(size_t)i * na + i] += lim / size / size;
          }
      });
      for (int i = 0; i < na; i++)
        for (int j = 0; j < na; j++) d2 += z.x[i] * z.x[j] * r.S[(size_t)i * na + j];
      sc = damp * std::min(1.0, z.len);
      if (sc * sc * d2 > .5) sc = std::sqrt(.5 / d2);
      for (int i = 0; i < na; i++)
        for (auto& c : act[i]) q.p[c.first] += sc * z.x[i] * c.second;
      if (few) {
        for (int i = 0; i < na; i++) printf("%s %.3f  ", names[i].c_str(), sc * z.x[i]);
        printf("\n");
      }
      save(outf, g, q.p, v[13]);
    }
    printf("%3d E %.7f +- %.7f var/N %.5f acc %.2f step %.3f neg %.4f spread %.3f | step2 %.4f x%.2f model %.2f gain %.6f low %d used %d  %.1fs%s\n",
           it, r.E, r.err, r.var, r.acc, q.step, r.neg, r.spread, d2, sc, z.share, z.gain / g.N, z.low, z.used,
           std::chrono::duration<D>(std::chrono::steady_clock::now() - t0).count(), last ? " final" : "");
    fflush(stdout);
  }
}
