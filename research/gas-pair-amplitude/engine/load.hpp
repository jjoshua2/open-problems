#pragma once
#include "geom.hpp"
#include <fstream>
#include <sstream>
#include <map>
// parameter files: lines "name type star value"; three-electron terms: "3v f1 f2 value" with f = type*100+star (3r and 3d: all pairs f1, f2, the others: f1 <= f2);
// "3c 0 0 value": their cap per electron, see wave.hpp (no line: no cap);
// lifts: "L k2 l2 K2 L2 q2 x2 value", the class of the lift in units of (2pi/L)^2; "M ...": the same for two like spins
inline bool full3(const std::string& n) { return n == "3r" || n == "3d"; }  // numbers for (f1, f2) and (f2, f1)
inline void save(const std::string& f, const Gas& g, const V& p, const std::string& note) {
  std::ofstream o(f);
  o.precision(14);
  o << "# " << g.n[0] << " " << g.n[1] << " " << g.rs << " " << note << "\n";
  for (auto& G : g.gr) {
    if (G.name == "3c") {
      if (G.stars && p[G.off] != 0) o << "3c 0 0 " << p[G.off] << "\n";
    } else if (G.name[0] == '3') {
      int m = 0;
      for (int a = 0; a < g.nf; a++)
        for (int b = full3(G.name) ? 0 : a; b < g.nf; b++, m++)
          if (p[G.off + m] != 0) o << G.name << " " << a / g.s3 * 100 + a % g.s3 << " " << b / g.s3 * 100 + b % g.s3 << " " << p[G.off + m] << "\n";
    } else if (G.name == "L" || G.name == "M") {
      for (int c = 0; c < G.stars; c++)
        if (p[G.off + c] != 0) {
          o << G.name;
          for (int x : (G.name == "L" ? g.cls : g.clm)[c]) o << " " << x;
          o << " " << p[G.off + c] << "\n";
        }
    } else
      for (int t = 0; t < G.types; t++)
        for (int s = 0; s < G.stars; s++)
          if (p[G.off + t * G.stars + s] != 0) o << G.name << " " << t << " " << s << " " << p[G.off + t * G.stars + s] << "\n";
  }
}
// place and value of one line of a parameter file; false: the line does not belong to the terms of g
inline bool entry(const std::string& l, const Gas& g, int& i, D& x) {
  if (l.empty() || l[0] == '#') return false;
  std::istringstream q(l);
  std::string n;
  int a, b;
  q >> n;
  if (n == "L" || n == "M") {
    auto& C = n == "L" ? g.cls : g.clm;
    std::array<int, 6> k;
    for (int& y : k) q >> y;
    q >> x;
    for (int c = 0; c < (int)C.size(); c++)
      if (C[c] == k) {
        i = g.off(n) + c;
        return true;
      }
    return false;
  }
  q >> a >> b >> x;
  int o = g.off(n);
  if (o < 0) return false;
  if (n == "3c") {
    i = o;
    return g.s3 > 0;
  }
  if (n[0] == '3') {
    int s1 = a % 100, s2 = b % 100;
    if (s1 >= g.s3 || s2 >= g.s3) return false;
    int f1 = a / 100 * g.s3 + s1, f2 = b / 100 * g.s3 + s2;
    if (full3(n)) {
      i = o + f1 * g.nf + f2;
      return true;
    }
    if (f1 > f2) std::swap(f1, f2);
    i = o + f1 * g.nf - f1 * (f1 - 1) / 2 + f2 - f1;
    return true;
  }
  for (auto& G : g.gr)
    if (G.name == n && b < G.stars) {
      i = o + a * G.stars + b;
      return true;
    }
  return false;
}
inline bool load(const std::string& f, const Gas& g, V& p) {
  std::ifstream in(f);
  if (!in) return false;
  p.assign(g.np, 0.0);
  std::string l;
  int i;
  D x;
  while (std::getline(in, l))
    if (entry(l, g, i, x)) p[i] = x;
  return true;
}
// a change of the state: parameters and by how much each of them moves. File (theory/modes.py): a line "mode name", then lines like those of a parameter file
using Mode = std::vector<std::pair<int, D>>;
inline std::vector<Mode> load_modes(const std::string& f, const Gas& g, std::vector<std::string>& names) {
  std::ifstream in(f);
  std::vector<Mode> m;
  std::string l;
  int i;
  D x;
  while (std::getline(in, l)) {
    if (l.rfind("mode ", 0) == 0) {
      m.emplace_back();
      names.push_back(l.substr(5));
    } else if (entry(l, g, i, x))
      m.back().push_back({i, x});
  }
  return m;
}
// the changes that a program works with. groups: names of terms, as U,Y,S,T,3v,3a,L (every number by itself), or @file with collective changes
inline std::vector<Mode> choose(const std::string& groups, const Gas& g, std::vector<std::string>& names) {
  if (groups[0] == '@') return load_modes(groups.substr(1), g, names);
  std::vector<Mode> m;
  std::string mask = "," + groups + ",";
  for (auto& G : g.gr) {
    if (mask.find("," + G.name + ",") == std::string::npos) continue;
    auto add = [&](int k, const std::string& n) {
      m.push_back({{G.off + k, 1.0}});
      names.push_back(G.name + " " + n);
    };
    if (G.name[0] == '3') {
      int k = 0;
      for (int a = 0; a < g.nf; a++)
        for (int b = full3(G.name) ? 0 : a; b < g.nf; b++, k++)
          if (g.n[1] || std::max(a, b) < g.s3) add(k,  // no unlike spins when all are alike
              std::to_string(a / g.s3 * 100 + a % g.s3) + " " + std::to_string(b / g.s3 * 100 + b % g.s3));
    } else
      for (int k = 0; k < (g.n[1] ? G.types : 1) * G.stars; k++) add(k, std::to_string(k / G.stars) + " " + std::to_string(k % G.stars));
  }
  return m;
}
