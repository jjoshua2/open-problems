#pragma once
#include "geom.hpp"
#include <fstream>
#include <sstream>
#include <map>
// parameter files: lines "name type star value"; three-electron terms: "3v f1 f2 value" with f = type*100+star;
// lifts: "L k2 l2 K2 L2 q2 x2 value", the class of the lift in units of (2pi/L)^2
inline void save(const std::string& f, const Gas& g, const V& p, const std::string& note) {
  std::ofstream o(f);
  o.precision(14);
  o << "# " << g.n[0] << " " << g.n[1] << " " << g.rs << " " << note << "\n";
  for (auto& G : g.gr) {
    if (G.name[0] == '3') {
      int m = 0;
      for (int a = 0; a < g.nf; a++)
        for (int b = a; b < g.nf; b++, m++)
          if (p[G.off + m] != 0) o << G.name << " " << a / g.s3 * 100 + a % g.s3 << " " << b / g.s3 * 100 + b % g.s3 << " " << p[G.off + m] << "\n";
    } else if (G.name == "L") {
      for (int c = 0; c < G.stars; c++)
        if (p[G.off + c] != 0) {
          o << "L";
          for (int x : g.cls[c]) o << " " << x;
          o << " " << p[G.off + c] << "\n";
        }
    } else
      for (int t = 0; t < G.types; t++)
        for (int s = 0; s < G.stars; s++)
          if (p[G.off + t * G.stars + s] != 0) o << G.name << " " << t << " " << s << " " << p[G.off + t * G.stars + s] << "\n";
  }
}
inline bool load(const std::string& f, const Gas& g, V& p) {
  std::ifstream in(f);
  if (!in) return false;
  p.assign(g.np, 0.0);
  std::string l;
  while (std::getline(in, l)) {
    if (l.empty() || l[0] == '#') continue;
    std::istringstream q(l);
    std::string n;
    int a, b;
    D x;
    q >> n;
    if (n == "L") {
      std::array<int, 6> k;
      for (int& y : k) q >> y;
      q >> x;
      for (int c = 0; c < (int)g.cls.size(); c++)
        if (g.cls[c] == k) p[g.off("L") + c] = x;
      continue;
    }
    q >> a >> b >> x;
    int o = g.off(n);
    if (o < 0) continue;
    if (n[0] == '3') {
      int s1 = a % 100, s2 = b % 100;
      if (s1 >= g.s3 || s2 >= g.s3) continue;
      int f1 = a / 100 * g.s3 + s1, f2 = b / 100 * g.s3 + s2;
      if (f1 > f2) std::swap(f1, f2);
      p[o + f1 * g.nf - f1 * (f1 - 1) / 2 + f2 - f1] = x;
    } else
      for (auto& G : g.gr)
        if (G.name == n && b < G.stars) p[o + a * G.stars + b] = x;
  }
  return true;
}
