// Expectation values of products of spin operators as sums of pair moments.
//
// A state that is invariant under spin rotations and time reversal is described by moments of
// matchings: disjoint pairs of sites. For up to three pairs a moment is the mean of a Pauli string in
// which each pair carries its own axis; for four pairs it is a coefficient (see README). This file
// writes Re<A' B>, the ground-state condition Re<A' [H, B]> and Re<[H, A]> in those moments, for a
// lattice given by its site permutations. A moment is named by the smallest image of its matching.
//
// All coefficients are integers (times the integer couplings that are passed in).
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <unordered_map>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif

using std::array;
using std::vector;
typedef int64_t i64;
typedef uint64_t u64;

namespace {

struct Word {  // coefficient * i^phase * product of Paulis at increasing sites
  i64 c;
  int phase;
  int n;
  array<int16_t, 12> site;
  array<int8_t, 12> axis;
};
typedef vector<Word> Poly;

// sigma_a sigma_b = i^phase sigma_c
inline int times(int a, int b, int &phase) {
  if (!a) return b;
  if (!b) return a;
  if (a == b) return 0;
  phase += (b - a + 3) % 3 == 1 ? 1 : 3;
  return 6 - a - b;
}

Word product(const Word &u, const Word &v) {
  Word w;
  w.c = u.c * v.c;
  int phase = u.phase + v.phase, i = 0, j = 0;
  w.n = 0;
  while (i < u.n || j < v.n) {
    int s, a;
    if (j == v.n || (i < u.n && u.site[i] < v.site[j])) {
      s = u.site[i]; a = u.axis[i++];
    } else if (i == u.n || v.site[j] < u.site[i]) {
      s = v.site[j]; a = v.axis[j++];
    } else {
      s = u.site[i]; a = times(u.axis[i++], v.axis[j++], phase);
    }
    if (a) {
      if (w.n == 12) { fprintf(stderr, "word too long\n"); abort(); }
      w.site[w.n] = s; w.axis[w.n++] = a;
    }
  }
  w.phase = phase & 3;
  return w;
}

Word word(i64 c, int phase, std::initializer_list<int> sites, std::initializer_list<int> axes) {
  Word w;
  w.c = c; w.phase = phase; w.n = 0;
  auto a = axes.begin();
  for (int s : sites) { w.site[w.n] = s; w.axis[w.n++] = *a++; }
  for (int i = 1; i < w.n; i++)
    for (int j = i; j && w.site[j] < w.site[j - 1]; j--) {
      std::swap(w.site[j], w.site[j - 1]);
      std::swap(w.axis[j], w.axis[j - 1]);
    }
  for (int i = 1; i < w.n; i++)
    if (w.site[i] == w.site[i - 1]) { fprintf(stderr, "repeated site in an operator\n"); abort(); }
  return w;
}

// One component of each multiplet. The factor i makes every inner product real.
Poly make(int type, const int32_t *s) {
  Poly p;
  int a = s[0], b = s[1], c = s[2];
  static const int perm[6][4] = {{1, 2, 3, 1}, {2, 3, 1, 1}, {3, 1, 2, 1}, {1, 3, 2, -1}, {3, 2, 1, -1}, {2, 1, 3, -1}};
  switch (type) {
    case 0: p.push_back(word(1, 1, {a}, {3})); break;                           // i Z
    case 1: p.push_back(word(1, 0, {a, b}, {1, 2}));                             // X Y - Y X
            p.push_back(word(-1, 0, {a, b}, {2, 1})); break;
    case 2: for (int x = 1; x < 4; x++) p.push_back(word(1, 1, {a, b, c}, {3, x, x})); break;  // i Z_a D_bc
    case 3: p.push_back(word(1, 0, {}, {})); break;                             // identity
    case 4: for (int x = 1; x < 4; x++) p.push_back(word(1, 0, {a, b}, {x, x})); break;        // D_ab
    case 5: for (auto &q : perm) p.push_back(word(q[3], 1, {a, b, c}, {q[0], q[1], q[2]})); break;  // i chi
    case 6: p.push_back(word(1, 0, {a, b}, {1, 2}));                             // X Y + Y X
            p.push_back(word(1, 0, {a, b}, {2, 1})); break;
    case 7:                                                                     // i ((a x b)_x Y_c + (a x b)_y X_c)
      p.push_back(word(1, 1, {a, b, c}, {2, 3, 2})); p.push_back(word(-1, 1, {a, b, c}, {3, 2, 2}));
      p.push_back(word(1, 1, {a, b, c}, {3, 1, 1})); p.push_back(word(-1, 1, {a, b, c}, {1, 3, 1})); break;
    case 8:                                                                     // i chi_abc D_de
      for (auto &q : perm)
        for (int x = 1; x < 4; x++)
          p.push_back(word(q[3], 1, {a, b, c, s[3], s[4]}, {q[0], q[1], q[2], x, x}));
      break;
    case 9: case 10: case 11: {                                                 // D_ab D_cd, (X Y -+ Y X)_ab D_cd
      static const int axes[3][3][3] = {{{1, 1, 1}, {2, 2, 1}, {3, 3, 1}}, {{1, 2, 1}, {2, 1, -1}, {0, 0, 0}}, {{1, 2, 1}, {2, 1, 1}, {0, 0, 0}}};
      for (auto &q : axes[type - 9])
        for (int x = 1; x < 4 && q[2]; x++) p.push_back(word(q[2], 0, {a, b, c, s[3]}, {q[0], q[1], x, x}));
      break;
    }
    case 12:                                                                    // i Re (X + iY)(X + iY)(X + iY)
      p.push_back(word(1, 1, {a, b, c}, {1, 1, 1})); p.push_back(word(-1, 1, {a, b, c}, {1, 2, 2}));
      p.push_back(word(-1, 1, {a, b, c}, {2, 1, 2})); p.push_back(word(-1, 1, {a, b, c}, {2, 2, 1})); break;
    default: abort();
  }
  return p;
}

Poly dagger(Poly p) {
  for (auto &w : p) w.phase = (4 - w.phase) & 3;
  return p;
}

struct Lattice {
  int n, stab;
  const int16_t *to_origin;  // [n][stab][n]: symmetries that carry a site to its orbit's first site
  vector<vector<array<int, 2>>> bonds;  // neighbour, coupling

  // The smallest image starts at the first site of an orbit, and the last bit says whether that is
  // site 0 or the first site of the second orbit. So up to four pairs fit in 64 bits for at most 512
  // sites. Fewer pairs give smaller numbers because the partner of the first site is never 0.
  u64 key(const int *s, int m) const {  // s = pairs, m sites
    u64 best = ~u64(0);
    int k = m / 2;
    for (int o = 0; o < m; o++)
      for (int g = 0; g < stab; g++) {
        const int16_t *q = to_origin + (size_t(s[o]) * stab + g) * n;
        int e[4];
        for (int i = 0; i < k; i++) {
          int x = q[s[2 * i]], y = q[s[2 * i + 1]];
          if (x > y) std::swap(x, y);
          int v = x << 9 | y, j = i;
          for (; j && e[j - 1] > v; j--) e[j] = e[j - 1];
          e[j] = v;
        }
        u64 v = e[0] & 511;
        for (int i = 1; i < k; i++) v = v << 18 | u64(e[i]);
        if (e[0] >> 9) v |= u64(1) << 63;
        best = std::min(best, v);
      }
    return best;
  }
};

typedef std::unordered_map<u64, i64> Terms;

// Adds the expectation value of a word: the sum over the ways to pair equal axes.
void pairings(const Lattice &lat, int *left, int m, int *out, int k, const int *axis_of, i64 c, Terms &t) {
  if (!m) { t[k ? lat.key(out, k) : 0] += c; return; }
  int a = left[0];
  for (int j = 1; j < m; j++) {
    if (axis_of[left[j]] != axis_of[a]) continue;
    int rest[12], r = 0;
    for (int i = 1; i < m; i++) if (i != j) rest[r++] = left[i];
    out[k] = a; out[k + 1] = left[j];
    pairings(lat, rest, r, out, k + 2, axis_of, c, t);
  }
}

void expect(const Lattice &lat, const Word &w, int extra_sign, Terms &t) {
  if (w.phase & 1) return;
  i64 c = w.c * extra_sign * (w.phase == 2 ? -1 : 1);
  int count[4] = {0, 0, 0, 0};
  for (int i = 0; i < w.n; i++) count[int(w.axis[i])]++;
  if (count[1] & 1 || count[2] & 1 || count[3] & 1) return;
  if (w.n > 8) { fprintf(stderr, "moment of more than eight spins\n"); abort(); }
  static thread_local vector<int> axis_of(4096);
  int left[12], out[12];
  for (int i = 0; i < w.n; i++) { left[i] = w.site[i]; axis_of[w.site[i]] = w.axis[i]; }
  pairings(lat, left, w.n, out, 0, axis_of.data(), c, t);
}

// [H, p] with H = sum J (sigma . sigma); only bonds that touch the operator count.
Poly commutator(const Lattice &lat, const Poly &p) {
  Poly out;
  for (const Word &w : p) {
    vector<array<int, 3>> near;
    for (int i = 0; i < w.n; i++)
      for (auto &b : lat.bonds[w.site[i]])
        near.push_back({std::min<int>(w.site[i], b[0]), std::max<int>(w.site[i], b[0]), b[1]});
    std::sort(near.begin(), near.end());
    near.erase(std::unique(near.begin(), near.end()), near.end());
    for (auto &b : near)
      for (int x = 1; x < 4; x++) {
        Word h = word(b[2], 0, {b[0], b[1]}, {x, x});
        Word u = product(h, w), v = product(w, h);
        if (u.phase == v.phase) continue;  // commute
        u.c *= 2;                          // products of Paulis either commute or anticommute
        out.push_back(u);
      }
  }
  return out;
}

}  // namespace

extern "C" {

// Rows: kind 0 Re<A'B>, kind 1 Re<A'[H,B]> - Re<[H,A']B> (twice the symmetric form), kind 2 Re<[H,A]>.
// Each row has its operators in ta, sa (5 sites) and tb, sb. Returns the number of entries.
i64 words_run(int n, int stab, const int16_t *to_origin, int nb, const int32_t *bonds, i64 rows, const int8_t *kind,
              const int8_t *ta, const int32_t *sa, const int8_t *tb, const int32_t *sb, i64 cap, i64 *row_out,
              u64 *key_out, i64 *val_out) {
  Lattice lat{n, stab, to_origin, vector<vector<array<int, 2>>>(n)};
  for (int i = 0; i < nb; i++) {
    lat.bonds[bonds[3 * i]].push_back({bonds[3 * i + 1], bonds[3 * i + 2]});
    lat.bonds[bonds[3 * i + 1]].push_back({bonds[3 * i], bonds[3 * i + 2]});
  }
  i64 total = 0;
  bool full = false;
#pragma omp parallel for schedule(dynamic, 256) num_threads(1)
  for (i64 r = 0; r < rows; r++) {
    if (full) continue;
    Terms t;
    Poly a = make(ta[r], sa + 5 * r);
    if (kind[r] == 2) {
      for (auto &w : commutator(lat, a)) expect(lat, w, 1, t);
    } else {
      a = dagger(a);
      Poly b = make(tb[r], sb + 5 * r);
      if (kind[r] == 0) {
        for (auto &u : a) for (auto &v : b) expect(lat, product(u, v), 1, t);
      } else {
        for (auto &u : a) for (auto &v : commutator(lat, b)) expect(lat, product(u, v), 1, t);
        for (auto &u : commutator(lat, a)) for (auto &v : b) expect(lat, product(u, v), -1, t);
      }
    }
    vector<std::pair<u64, i64>> e;
    for (auto &x : t) if (x.second) e.push_back(x);
    std::sort(e.begin(), e.end());
    i64 at;
#pragma omp atomic capture
    { at = total; total += i64(e.size()); }
    if (at + i64(e.size()) > cap) { full = true; continue; }
    for (auto &x : e) { row_out[at] = r; key_out[at] = x.first; val_out[at++] = x.second; }
  }
  return full ? -1 : total;
}
}
