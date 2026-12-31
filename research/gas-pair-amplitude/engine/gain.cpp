// one-step gain of further ingredients on top of the trained ones, free of the noise bias.
// usage: gain lattice nu nd rs qJ qB qS qT q3 dL params samples base(list) seed ; every other group is tried alone, then all together
#include "vmc.hpp"
int main(int c, char** v) {
  Gas g;
  g.setup(v[1], atoi(v[2]), atoi(v[3]), atof(v[4]), atoi(v[5]), atoi(v[6]), atoi(v[7]), atoi(v[8]), atoi(v[9]), v[10]);
  v += 2;
  c -= 2;
  V p;
  if (!load(v[9], g, p)) return 1;
  long M = atol(v[10]);
  std::string mask = std::string(",") + v[11] + ",";
  std::vector<int> act, gi;
  std::vector<std::string> nm;
  std::vector<bool> base;
  int k = 0;
  for (auto& G : g.gr) {
    bool b = mask.find("," + G.name + ",") != std::string::npos;
    int T = g.n[1] ? G.types : 1;
    for (int t = 0; t < T; t++)
      for (int s = 0; s < G.stars; s++) {
        bool b2 = b && (p[G.off + t * G.stars + s] != 0);
        act.push_back(G.off + t * G.stars + s);
        gi.push_back(b2 ? -1 : k);
      }
    nm.push_back(G.name + (b ? " more waves" : ""));
    k++;
  }
  VMC q(g, p, c > 12 ? atoi(v[12]) : 7);
  int na = act.size();
  Res r = q.run(M, act, true, 2);
  printf("E %.6f +- %.6f var/N %.5f, %d functions\n", r.E, r.err, r.var, na);
  int nb = r.cov.size();
  auto gain = [&](const std::vector<int>& u, D& err) {
    int n = u.size();
    V K((size_t)n * n), S = K;
    for (int i = 0; i < n; i++)
      for (int j = 0; j < n; j++) {
        K[(size_t)i * n + j] = r.K[(size_t)u[i] * na + u[j]];
        S[(size_t)i * n + j] = r.S[(size_t)u[i] * na + u[j]];
      }
    ridge(n, K, S, .02 * gap(g));
    Modes m(n, K, S, .8 * gap(g));
    std::vector<V> cv(nb, V(n));
    for (int B = 0; B < nb; B++)
      for (int i = 0; i < n; i++) cv[B][i] = r.cov[B][u[i]];
    V tot(n, 0.0);
    std::vector<V> y(nb);
    for (int B = 0; B < nb; B++) {
      y[B] = m.solve(cv[B]);
      for (int i = 0; i < n; i++) tot[i] += cv[B][i];
    }
    V x(nb);
    D a = 0, e = 0;
    for (int B = 0; B < nb; B++) {
      D s = 0;
      for (int i = 0; i < n; i++) s += (tot[i] - cv[B][i]) * y[B][i];
      x[B] = s / (nb - 1);
      a += x[B] / nb;
    }
    for (D z : x) e += (z - a) * (z - a);
    err = 2 * std::sqrt(e / nb / (nb - 1)) / g.N;
    return a / g.N;
  };
  std::vector<int> b0, all;
  for (int i = 0; i < na; i++) {
    if (gi[i] < 0) b0.push_back(i);
    all.push_back(i);
  }
  D e0, g0 = gain(b0, e0);
  printf("trained ones again: %.2f +- %.2f x1e-5 Ha per electron\n", g0 * 1e5, e0 * 1e5);
  for (int z = 0; z < k; z++) {
    std::vector<int> u = b0;
    for (int i = 0; i < na; i++)
      if (gi[i] == z) u.push_back(i);
    if (u.size() == b0.size()) continue;
    D e, x = gain(u, e);
    printf("%-14s %3d: gain %.2f +- %.2f\n", nm[z].c_str(), (int)(u.size() - b0.size()), (x - g0) * 1e5, e * 1e5);
  }
  std::vector<std::pair<D, std::string>> L;
  for (const char* n : {"L", "M"}) {
    auto& C = n[0] == 'L' ? g.cls : g.clm;
    int o = g.off(n), nL = C.size();
    for (int z = 0; z < na; z++)
      if (gi[z] >= 0 && act[z] >= o && act[z] < o + nL) {
        std::vector<int> u = b0;
        u.push_back(z);
        D e, x = gain(u, e);
        auto& k = C[act[z] - o];
        char s[120];
        snprintf(s, 120, "   lift %s (%d,%d)->(%d,%d) q2 %d/%d: %.2f +- %.2f", n, k[0], k[1], k[2], k[3], k[4], k[5], (x - g0) * 1e5, e * 1e5);
        L.push_back({-x, s});
      }
  }
  std::sort(L.begin(), L.end());
  for (int i = 0; i < (int)L.size() && i < 14; i++) printf("%s\n", L[i].second.c_str());
  D e, x = gain(all, e);
  printf("everything     %3d: gain %.2f +- %.2f\n", (int)(all.size() - b0.size()), (x - g0) * 1e5, e * 1e5);
}
