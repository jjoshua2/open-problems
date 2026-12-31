// Independent check of the operator identity behind a certificate (referee's own code; shares nothing with words.cpp).
//
// W = E_site - sum_blocks { sum_ijr Z_ij(r) (O_i - m_i)' T_r (O_j - m_j) + 2 sum_j beta_j (O_j - m_j) + alpha } - lam0 (n - n0) - sum_X lam_X [H, X]
// is expanded on the infinite lattice into normal-ordered words, by plain exchange of neighbouring operators.
// Words are taken modulo translations. All entries (i, j, r) of Z are used one by one: no lattice symmetry is assumed for Z.
// Input (stdin-free, binary-free): a text file with terms
//   P nwords                      begin polynomial, then lines: coef nops x y s d x y s d ...
// and jobs
//   G coef left right rx ry       adds coef * (poly left)' T_r (poly right)
//   L coef poly                   adds coef * poly
// Output: text lines  coef nops x y s d ...   of the translation-reduced normal-ordered words.
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <cstring>
#include <string>
#include <unordered_map>
#include <vector>
#include <algorithm>
#include <cmath>
using namespace std;
struct Op { int x, y, s, d; };
typedef vector<Op> Word;
struct Term { double c; Word w; };
typedef vector<Term> Poly;
// order: creation operators first; inside a kind by x, y, s
static inline int key(const Op &o) { return (o.d ? 0 : 1 << 20) + ((o.x + 100) << 11) + ((o.y + 100) << 1) + o.s; }
unordered_map<string, double> *sum_;
unordered_map<string, double> memo;
void store(double c, const Word &w) {
  // translation: smallest x and smallest y become 0
  int mx = 1000, my = 1000;
  for (auto &o : w) { mx = min(mx, o.x); my = min(my, o.y); }
  string k;
  k.reserve(w.size() * 2);
  for (auto &o : w) { k.push_back(char(1 + (o.x - mx) * 16 + (o.y - my))); k.push_back(char(1 + o.s + 2 * o.d)); }
  (*sum_)[k] += c;
}
// insertion sort with anticommutators; explicit recursion on the contraction terms
void order(double c, Word w) {
  size_t i = 1;
  while (i < w.size()) {
    size_t j = i;
    bool dead = false;
    while (j > 0) {
      Op a = w[j - 1], b = w[j];
      int ka = key(a), kb = key(b);
      if (ka < kb) break;
      if (ka == kb) { dead = true; break; }
      if (a.d != b.d && a.x == b.x && a.y == b.y && a.s == b.s) {   // c c' = 1 - c' c
        Word v;
        v.reserve(w.size());
        for (size_t l = 0; l < w.size(); l++) if (l != j && l != j - 1) v.push_back(w[l]);
        order(c, v);
      }
      swap(w[j - 1], w[j]);
      c = -c;
      j--;
    }
    if (dead) return;
    i++;
  }
  store(c, w);
}
int main(int argc, char **argv) {
  FILE *f = fopen(argv[1], "r"), *g = fopen(argv[2], "w");
  sum_ = &memo;
  vector<Poly> polys;
  char t[4];
  long jobs = 0;
  while (fscanf(f, "%3s", t) == 1) {
    if (t[0] == 'P') {
      int n; if (fscanf(f, "%d", &n) != 1) return 1;
      Poly p;
      for (int i = 0; i < n; i++) {
        Term a; int m; if (fscanf(f, "%lf %d", &a.c, &m) != 2) return 1;
        for (int j = 0; j < m; j++) { Op o; if (fscanf(f, "%d %d %d %d", &o.x, &o.y, &o.s, &o.d) != 4) return 1; a.w.push_back(o); }
        p.push_back(a);
      }
      polys.push_back(p);
    } else if (t[0] == 'G') {
      double c; int l, r, x, y; if (fscanf(f, "%lf %d %d %d %d", &c, &l, &r, &x, &y) != 5) return 1;
      for (auto &a : polys[l]) for (auto &b : polys[r]) {
        Word w;
        for (int i = int(a.w.size()) - 1; i >= 0; i--) { Op o = a.w[i]; o.d = 1 - o.d; w.push_back(o); }   // hermitian conjugate
        for (auto o : b.w) { o.x += x; o.y += y; w.push_back(o); }
        order(c * a.c * b.c, w);
      }
      jobs++;
    } else if (t[0] == 'L') {
      double c; int l; if (fscanf(f, "%lf %d", &c, &l) != 2) return 1;
      for (auto &a : polys[l]) order(c * a.c, a.w);
      jobs++;
    }
  }
  // --- reduction by hermitian conjugation and, with square = 1, by the eight point operations ---
  // output lines:  mode kinds(string of 1 = creation, 0 = annihilation, unpaired operators in order) then idx:value ...
  for (int square = 0; square < 2; square++) {
    unordered_map<string, vector<double>> cls;
    double constant = 0;
    int span = 0;
    static const int P[8][4] = {{1,0,0,1},{-1,0,0,1},{1,0,0,-1},{-1,0,0,-1},{0,1,1,0},{0,-1,1,0},{0,1,-1,0},{0,-1,-1,0}};
    for (auto &e : memo) {
      const string &k = e.first;
      int n = k.size() / 2;
      if (!n) { constant += e.second; continue; }
      struct S { int x, y, c, a; };                       // site with bit masks of the spins of its creation / annihilation operators
      vector<S> site;
      Word w;
      int nc = 0;
      for (int i = 0; i < n; i++) {
        int p = (unsigned char)k[2 * i] - 1, q = (unsigned char)k[2 * i + 1] - 1;
        Op o{p / 16, p % 16, q & 1, q >> 1};
        w.push_back(o); nc += o.d;
        span = max(span, max(o.x, o.y) + 1);
        size_t j = 0;
        while (j < site.size() && (site[j].x != o.x || site[j].y != o.y)) j++;
        if (j == site.size()) site.push_back({o.x, o.y, 0, 0});
        (o.d ? site[j].c : site[j].a) |= 1 << o.s;
      }
      if (2 * nc != n) { fprintf(stderr, "word that changes the particle number\n"); return 2; }
      string best; vector<pair<string, double>> hits;     // (class + spin index, sign)
      vector<pair<int, double>> at;
      for (int g = 0; g < (square ? 8 : 1); g++) for (int conj = 0; conj < 2; conj++) {
        // image of the word: conjugation exchanges creation and annihilation, (C(a) A(b))' = C(b) A(a) for equal numbers of both
        Word v = w;
        for (auto &o : v) {
          int x = P[g][0] * o.x + P[g][1] * o.y, y = P[g][2] * o.x + P[g][3] * o.y;
          o.x = x; o.y = y; if (conj) o.d = 1 - o.d;
        }
        int mx = 1000, my = 1000;
        for (auto &o : v) { mx = min(mx, o.x); my = min(my, o.y); }
        for (auto &o : v) { o.x -= mx; o.y -= my; }
        // creation operators first, keeping their relative order (both blocks have equal length after conjugation: no sign, see above)
        Word u;
        for (auto &o : v) if (o.d) u.push_back(o);
        for (auto &o : v) if (!o.d) u.push_back(o);
        double sg = 1;
        for (int i = 0; i < n; i++) for (int j = i + 1; j < n; j++) if (u[i].d == u[j].d && key(u[i]) > key(u[j])) sg = -sg;
        sort(u.begin(), u.end(), [](const Op &a, const Op &b) { return key(a) < key(b); });
        // skeleton without spins; spins of the unpaired operators
        string sk, kinds; int idx = 0;
        for (int i = 0; i < n; i++) {
          bool twin = false;
          for (int j = 0; j < n; j++) if (j != i && u[j].d == u[i].d && u[j].x == u[i].x && u[j].y == u[i].y) twin = true;
          sk.push_back(char(1 + u[i].x * 16 + u[i].y)); sk.push_back(char(1 + u[i].d));
          if (!twin) { idx = 2 * idx + u[i].s; kinds.push_back(u[i].d ? '1' : '0'); }
        }
        sk.push_back('|'); sk += kinds;
        if (at.empty() || sk < best) { best = sk; at.clear(); }
        if (sk == best) at.push_back({idx, sg});
      }
      auto &v = cls[best];
      size_t m = best.size() - 1 - best.rfind('|');
      if (v.empty()) v.assign(size_t(1) << m, 0.0);
      for (auto &h : at) v[h.first] += e.second * h.second / at.size();
    }
    fprintf(g, "M %d %d %zu %.17g\n", square, span, cls.size(), constant);
    for (auto &c : cls) {
      string kinds = c.first.substr(c.first.rfind('|') + 1);
      fprintf(g, "C %s", kinds.empty() ? "-" : kinds.c_str());
      string sk = c.first.substr(0, c.first.rfind('|'));
      fprintf(g, " %zu", sk.size() / 2);
      for (size_t i = 0; i < sk.size(); i += 2) { int p = (unsigned char)sk[i] - 1; fprintf(g, " %d %d %d", p / 16, p % 16, (unsigned char)sk[i + 1] - 1); }
      int nz = 0; for (double x : c.second) nz += x != 0;
      fprintf(g, " %d", nz);
      for (size_t i = 0; i < c.second.size(); i++) if (c.second[i] != 0) fprintf(g, " %zu %.17g", i, c.second[i]);
      fprintf(g, "\n");
    }
  }
  fprintf(stderr, "%ld jobs, %zu words\n", jobs, memo.size());
  fclose(g);
}
