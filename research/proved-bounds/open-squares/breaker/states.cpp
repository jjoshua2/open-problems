// Means of operator products in explicit states of the real cell. The state is a product of singlets on clusters of eight
// sites (or fewer) that may lie anywhere on the lattice. Sites are renumbered so that cluster c owns bits 8c .. 8c+7; the
// mean of a Pauli word is then a product of table entries, one per cluster.
//
// A word is i^p W(x, z), W = product over sites of X (x bit), Z (z bit), Y (both). W(x,z) = i^|x&z| X^x Z^z, hence
//   W(x1,z1) W(x2,z2) = i^(|x1&z1| + |x2&z2| + 2|z1&x2| - |x3&z3|) W(x3,z3), x3 = x1^x2, z3 = z1^z2.
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <algorithm>
#include <map>
#include <utility>
#include <vector>
#ifndef NW
#define NW 2                                        // 64 NW sites at most
#endif
struct Mask {
  uint64_t w[NW] = {};
  Mask() {}
  explicit Mask(int s) { w[s >> 6] = uint64_t(1) << (s & 63); }
  bool has(int s) const { return w[s >> 6] >> (s & 63) & 1; }
  bool any() const { uint64_t a = 0; for (int i = 0; i < NW; i++) a |= w[i]; return a; }
  bool operator<(const Mask &o) const { for (int i = 0; i < NW; i++) if (w[i] != o.w[i]) return w[i] < o.w[i]; return false; }
  bool operator==(const Mask &o) const { for (int i = 0; i < NW; i++) if (w[i] != o.w[i]) return false; return true; }
  bool operator!=(const Mask &o) const { return !(*this == o); }
};
#define EACH(name, expr) static inline Mask operator name(const Mask &a, const Mask &b) { Mask c; for (int i = 0; i < NW; i++) c.w[i] = expr; return c; }
EACH(^, a.w[i] ^ b.w[i])
EACH(&, a.w[i] & b.w[i])
EACH(|, a.w[i] | b.w[i])
EACH(-, a.w[i] & ~b.w[i])                           // bits of a that are not in b
struct Word { Mask x, z; int p; double c; };
typedef std::vector<Word> Op;
static inline int pop(const Mask &a) { int n = 0; for (int i = 0; i < NW; i++) n += __builtin_popcountll(a.w[i]); return n; }
static inline Word mul(const Word &a, const Word &b) {
  Word w; w.x = a.x ^ b.x; w.z = a.z ^ b.z; w.c = a.c * b.c;
  w.p = (a.p + b.p + pop(a.x & a.z) + pop(b.x & b.z) + 2 * pop(a.z & b.x) - pop(w.x & w.z)) & 3;
  return w;
}
static Word one(double c, int p) { return Word{Mask(), Mask(), p, c}; }
static Word put(Word w, int s, int axis) {          // axis 1 X, 2 Y, 3 Z on a site that is still free
  Mask b(s);
  if (((w.x | w.z) & b).any()) { fprintf(stderr, "site used twice\n"); abort(); }
  if (axis != 3) w.x = w.x | b;
  if (axis != 1) w.z = w.z | b;
  return w;
}
static Op times(const Op &a, const Op &b) { Op o; for (auto &u : a) for (auto &v : b) o.push_back(mul(u, v)); return o; }
static Op scaled(Op a, double c, int p) { for (auto &w : a) { w.c *= c; w.p = (w.p + p) & 3; } return a; }
static Op plus(Op a, const Op &b) { a.insert(a.end(), b.begin(), b.end()); return a; }
static Op sigma(int s, int axis) { return {put(one(1, 0), s, axis)}; }
static Op dot(int a, int b) { Op o; for (int x = 1; x < 4; x++) o.push_back(put(put(one(1, 0), a, x), b, x)); return o; }
static Op cross(int a, int b, int axis) {           // (sigma_a x sigma_b)_axis
  int u = axis % 3 + 1, v = u % 3 + 1;
  return {put(put(one(1, 0), a, u), b, v), put(put(one(-1, 0), a, v), b, u)};
}
static Op tensor(int a, int b) { return {put(put(one(1, 0), a, 1), b, 2), put(put(one(1, 0), a, 2), b, 1)}; }
static Op chi(int a, int b, int c) { Op o; for (int x = 1; x < 4; x++) o = plus(o, times(sigma(a, x), cross(b, c, x))); return o; }
static Op make(int t, const int *s) {
  switch (t) {
    case 0: return scaled(sigma(s[0], 3), 1, 1);
    case 1: return cross(s[0], s[1], 3);
    case 2: return scaled(times(sigma(s[0], 3), dot(s[1], s[2])), 1, 1);
    case 3: return {one(1, 0)};
    case 4: return dot(s[0], s[1]);
    case 5: return scaled(chi(s[0], s[1], s[2]), 1, 1);
    case 6: return tensor(s[0], s[1]);
    case 7: return scaled(plus(times(cross(s[0], s[1], 1), sigma(s[2], 2)), times(cross(s[0], s[1], 2), sigma(s[2], 1))), 1, 1);
    case 8: return scaled(times(chi(s[0], s[1], s[2]), dot(s[3], s[4])), 1, 1);
    case 9: return times(dot(s[0], s[1]), dot(s[2], s[3]));
    case 10: return times(cross(s[0], s[1], 3), dot(s[2], s[3]));
    case 11: return times(tensor(s[0], s[1]), dot(s[2], s[3]));
  }
  abort();
}
static Op dagger(Op a) { for (auto &w : a) w.p = (4 - w.p) & 3; return a; }   // W(x,z) is Hermitian
struct State {
  const double *t;
  inline double mean(const Mask &x, const Mask &z) const {
    double m = 1;
    const uint64_t *X = x.w, *Z = z.w;
    for (int h = 0; h < NW; h++) {
      uint64_t a = X[h] | Z[h];
      while (a) {
        int k = __builtin_ctzll(a) >> 3;
        m *= t[(size_t(8 * h + k) << 16) | ((Z[h] >> (8 * k) & 255) << 8) | (X[h] >> (8 * k) & 255)];
        if (m == 0) return 0;
        a &= ~(uint64_t(255) << (8 * k));
      }
    }
    return m;
  }
};
static void add(const State &st, const Word &w, double &re, double &im) {
  double v = w.c * st.mean(w.x, w.z);
  if (w.p == 0) re += v; else if (w.p == 2) re -= v; else if (w.p == 1) im += v; else im -= v;
}
struct Bond { int a, b; double J; };
static Op commute(const std::vector<Bond> &H, const Op &o) {      // [H, o], H = sum J sigma.sigma
  Mask where;
  for (auto &w : o) where = where | w.x | w.z;
  Op out;
  for (auto &b : H) {
    if (!where.has(b.a) && !where.has(b.b)) continue;
    Op d = dot(b.a, b.b);
    for (auto &h : d) for (auto &w : o) {
      Word u = mul(h, w), v = mul(w, h);
      if (u.p == v.p) continue;                  // they commute; otherwise vu = -uv
      u.c *= 2 * b.J;
      if (u.p & 2) { u.c = -u.c; u.p &= 1; }
      out.push_back(u);
    }
  }
  // merge equal words
  std::sort(out.begin(), out.end(), [](const Word &a, const Word &b) { return a.x != b.x ? a.x < b.x : a.z != b.z ? a.z < b.z : a.p < b.p; });
  Op sum;
  for (auto &w : out) {
    if (!sum.empty() && sum.back().x == w.x && sum.back().z == w.z && sum.back().p == w.p) sum.back().c += w.c;
    else sum.push_back(w);
  }
  Op left;
  for (auto &w : sum) if (w.c != 0) left.push_back(w);
  return left;
}
extern "C" {
// Table of <W(x,z)> for a real vector on k <= 8 sites, entry (z << 8 | x).
void table(int k, const double *f, double *t) {
  int n = 1 << k;
  std::vector<double> g(n);
  for (int x = 0; x < n; x++) {
    for (int s = 0; s < n; s++) g[s] = f[s ^ x] * f[s];
    for (int h = 1; h < n; h *= 2)
      for (int i = 0; i < n; i += 2 * h) for (int j = i; j < i + h; j++) { double a = g[j], b = g[j + h]; g[j] = a + b; g[j + h] = a - b; }
    for (int z = 0; z < n; z++) {
      int y = __builtin_popcount(x & z);
      t[z << 8 | x] = y & 1 ? 0.0 : (y & 2 ? -g[z] : g[z]);       // i^|x&z|; odd powers belong to means that vanish for real f
    }
  }
}
// V[i, j, r] = mean over the group of <(g O_i)' (g T_r O_j)> (kind 0) or of <(gO_i)' [H, gT_rO_j]> - <[H, (gO_i)'] gT_rO_j> (kind 1).
// Returns the largest imaginary part met.
double gram(int kind, int n, const int *type, const int *sites, int nc, const int *trans, int ns, int ng, const int *group,
            int nb, const int *bonds, const double *J, const double *tab, double *V) {
  State st{tab};
  std::vector<Bond> H;
  for (int i = 0; i < nb; i++) H.push_back({bonds[2 * i], bonds[2 * i + 1], J[i]});
  for (size_t i = 0; i < size_t(n) * n * nc; i++) V[i] = 0;
  double worst = 0;
  std::vector<Op> left(n), leftH(kind ? n : 0), right(size_t(n) * nc), rightH(kind ? size_t(n) * nc : 0);
  for (int g = 0; g < ng; g++) {
    const int *q = group + size_t(g) * ns;                       // site -> bit after the symmetry
    for (int j = 0; j < n; j++) {
      int s[5];
      for (int k = 0; k < 5; k++) s[k] = sites[5 * j + k] < 0 ? 0 : q[sites[5 * j + k]];
      left[j] = dagger(make(type[j], s));
      if (kind) leftH[j] = commute(H, left[j]);
      for (int r = 0; r < nc; r++) {
        const int *t = trans + size_t(r) * ns;
        for (int k = 0; k < 5; k++) s[k] = sites[5 * j + k] < 0 ? 0 : q[t[sites[5 * j + k]]];
        right[size_t(j) * nc + r] = make(type[j], s);
        if (kind) rightH[size_t(j) * nc + r] = commute(H, right[size_t(j) * nc + r]);
      }
    }
    for (int i = 0; i < n; i++)
      for (size_t k = 0; k < size_t(n) * nc; k++) {
        double re = 0, im = 0;
        if (!kind) { for (auto &u : left[i]) for (auto &v : right[k]) add(st, mul(u, v), re, im); }
        else {
          for (auto &u : left[i]) for (auto &v : rightH[k]) add(st, mul(u, v), re, im);
          double a = 0, b = 0;
          for (auto &u : leftH[i]) for (auto &v : right[k]) add(st, mul(u, v), a, b);
          re -= a; im -= b;
        }
        V[size_t(i) * n * nc + k] += re / ng;
        if (im > worst) worst = im; if (-im > worst) worst = -im;
      }
  }
  return worst;
}
// Mean over the group of <[H, A_e]> for operators A_e.
void stationary(int n, const int *type, const int *sites, int ns, int ng, const int *group, int nb, const int *bonds, const double *J,
                const double *tab, double *out) {
  State st{tab};
  std::vector<Bond> H;
  for (int i = 0; i < nb; i++) H.push_back({bonds[2 * i], bonds[2 * i + 1], J[i]});
  for (int e = 0; e < n; e++) {
    double re = 0, im = 0;
    for (int g = 0; g < ng; g++) {
      int s[5];
      for (int k = 0; k < 5; k++) s[k] = sites[5 * e + k] < 0 ? 0 : group[size_t(g) * ns + sites[5 * e + k]];
      for (auto &w : commute(H, make(type[e], s))) add(st, w, re, im);
    }
    out[e] = re / ng;
  }
}
// Upper bound for a sum of operators sum_t c_t Re<O_i' T_r O_j> (kind 0) or the kind 1 form, in any state with all symmetries:
// expand in Pauli words, drop words that vanish by spin rotations and time reversal, add up words that a lattice symmetry or
// a permutation of the axes carries into each other, and count 1 for every word. Returns the constant term, others in rest.
double words_bound(int m, const int *kind, const int *ti, const int *si, const int *tj, const int *sj, const double *c, int ns, int ng,
                   const int *group, int nb, const int *bonds, const double *J, double *rest, long *count) {
  std::vector<Bond> H;
  for (int i = 0; i < nb; i++) H.push_back({bonds[2 * i], bonds[2 * i + 1], J[i]});
  typedef std::pair<Mask, Mask> Key;
  std::map<Key, double> raw, sum;
  double constant = 0;
  auto put_in = [&](const Word &w, double f) {
    if (w.p & 1) return;                                        // imaginary: no real part
    int y = pop(w.x & w.z), x = pop(w.x - w.z), z = pop(w.z - w.x);
    if ((x | y | z) & 1) return;
    double v = (w.p == 2 ? -1 : 1) * w.c * f;
    if (!(x + y + z)) constant += v; else raw[Key(w.x, w.z)] += v;
  };
  for (int t = 0; t < m; t++) {
    Op a = dagger(make(ti[t], si + 5 * t)), b = make(tj[t], sj + 5 * t);
    if (!kind[t]) { for (auto &u : a) for (auto &v : b) put_in(mul(u, v), c[t]); }
    else {
      Op ha = commute(H, a), hb = commute(H, b);
      for (auto &u : a) for (auto &v : hb) put_in(mul(u, v), c[t]);
      for (auto &u : ha) for (auto &v : b) put_in(mul(u, v), -c[t]);
    }
  }
  for (auto &e : raw) {
    const Mask &x = e.first.first, &z = e.first.second;
    Key best;
    bool first = true;
    std::vector<int> on;
    for (int s = 0; s < ns; s++) if (x.has(s) || z.has(s)) on.push_back(s);
    for (int g = 0; g < ng; g++) {
      Mask X, Z;
      for (int s : on) { int t = group[size_t(g) * ns + s]; if (x.has(s)) X = X | Mask(t); if (z.has(s)) Z = Z | Mask(t); }
      const Mask A[6][2] = {{X, Z}, {Z, X}, {X, X ^ Z}, {X ^ Z, Z}, {Z, X ^ Z}, {X ^ Z, X}};
      for (auto &q : A) { Key k(q[0], q[1]); if (first || k < best) best = k; first = false; }
    }
    sum[best] += e.second;
  }
  *rest = 0; *count = sum.size();
  for (auto &e : sum) *rest += e.second < 0 ? -e.second : e.second;
  return constant;
}
// Mean of sigma_a . sigma_b, for the energy.
double bond(int a, int b, const double *tab) { State st{tab}; double re = 0, im = 0; for (auto &w : dot(a, b)) add(st, w, re, im); return re; }
}
