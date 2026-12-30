// Expectation values of products of fermion operators as combinations of basis moments.
//
// The state has the translations and the eight point operations of the square lattice, spin rotations,
// fixed particle number, and it is real. A product is normal ordered: creation operators first, each
// kind sorted by site and spin. Its skeleton says how many creation and annihilation operators every
// site carries. The skeleton is replaced by its smallest image under the lattice symmetries and
// hermitian conjugation. The spins of the singly carried operators form an invariant tensor; its
// components on ballot patterns are the basis moments, and `table` writes all others in them. If several
// symmetries give the same smallest image, their results are averaged (weights are powers of 1/2, exact).
//
// Sites are points of the infinite lattice, so the result holds on every cell in which the sites of the
// product stay distinct; or they are points of one square cell.
#include <malloc.h>
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <unordered_map>
#include <vector>
typedef int64_t i64;
typedef uint32_t u32;
typedef uint64_t u64;
typedef unsigned __int128 Key;

namespace {

const int MOST = 12;                       // operators per word
const int PAIRS = 6;                       // tables for 0 to 5 pairs of unpaired spins
const int CATALAN[PAIRS] = {1, 1, 2, 5, 14, 42};
const u32 UPS = 0x55555555u;

struct Hash {
  size_t operator()(Key k) const {
    u64 a = u64(k), b = u64(k >> 64);
    a ^= b * 0x9E3779B97F4A7C15ull; a ^= a >> 29; a *= 0xBF58476D1CE4E5B9ull;
    return a ^ (a >> 32);
  }
};
std::unordered_map<Key, int, Hash> number;  // basis moment -> index
std::vector<Key> names;
std::vector<double> table[PAIRS];             // [pairs][pattern * CATALAN + basis pattern]
int side = 0, high = 0;                    // sides of the cell, or 0 for the infinite lattice

inline int wrap(int x) { return side ? (x % side + side) % side : x; }
inline int wrap_y(int y) { return side ? (y % high + high) % high : y; }

struct Term { u32 a, b; i64 v; };          // v * (creation operators a)(annihilation operators b)

void add(std::vector<Term> &t, u32 a, u32 b, i64 v) {
  for (auto &x : t) if (x.a == a && x.b == b) { x.v += v; return; }
  t.push_back({a, b, v});
}

inline int odd(u32 x) { return __builtin_popcount(x) & 1; }
inline u32 above(u32 mask, int bit) { return bit == 31 ? 0 : mask >> (bit + 1); }

// Multiplies a sum of normal-ordered products by one operator from the right.
void times(std::vector<Term> &t, int bit, int dagger) {
  std::vector<Term> out;
  for (auto &x : t) {
    u32 one = 1u << bit;
    if (dagger) {
      if (!(x.a & one)) add(out, x.a | one, x.b, odd(x.b) ^ odd(above(x.a, bit)) ? -x.v : x.v);
      if (x.b & one) add(out, x.a, x.b & ~one, odd(above(x.b, bit)) ? -x.v : x.v);
    } else if (!(x.b & one)) {
      add(out, x.a, x.b | one, odd(above(x.b, bit)) ? -x.v : x.v);
    }
  }
  t.swap(out);
}

typedef std::vector<std::pair<int, double>> Result;

bool closed = false;                       // no new moments: unknown ones get the number -1

int index(Key name) {
  if (closed) { auto it = number.find(name); return it == number.end() ? -1 : it->second; }
  auto it = number.emplace(name, int(names.size()));
  if (it.second) names.push_back(name);
  return it.first->second;
}

// Sign of sorting the creation and the annihilation operators by a new order of the sites.
int parity(int m, const u32 part[2][8], int conj, const int *order) {
  int sign = 0, place[8];
  for (int j = 0; j < m; j++) place[order[j]] = j;
  for (int kind = 0; kind < 2; kind++)
    for (int i = 0; i < m; i++)
      for (int j = i + 1; j < m; j++)
        if (place[i] > place[j]) sign ^= __builtin_popcount(part[kind][i]) & __builtin_popcount(part[kind][j]) & 1;
  return sign;
}

// Adds v <product> to `out`. Returns false for a product on more than eight sites or with more than ten unpaired spins.
bool expect(const int (*site)[2], const Term &x, Result &out) {
  if (__builtin_popcount(x.a) != __builtin_popcount(x.b) || __builtin_popcount(x.a & UPS) != __builtin_popcount(x.b & UPS)) return true;
  if (!x.a) { out.push_back({0, double(x.v)}); return true; }
  int m = 0, single = 0, px[8], py[8];
  u32 part[2][8];                          // creation and annihilation spins of each site
  for (int i = 0; i < 16; i++) {
    u32 a = x.a >> (2 * i) & 3, b = x.b >> (2 * i) & 3;
    if (!(a | b)) continue;
    single += (__builtin_popcount(a) & 1) + (__builtin_popcount(b) & 1);
    if (m == 8 || single > 2 * (PAIRS - 1)) return false;
    px[m] = site[i][0]; py[m] = site[i][1]; part[0][m] = a; part[1][m++] = b;
  }
  typedef std::array<uint16_t, 8> Code;
  Code best;
  best.fill(0xffff);
  struct Image { int conj, order[8]; } found[128];
  int count = 0;
  for (int g = 0; g < (side == high ? 8 : 4); g++) {        // a rectangle has no diagonal mirrors
    int ux[8], uy[8], lx = 1 << 20, ly = 0;
    for (int i = 0; i < m; i++) {
      ux[i] = px[i]; uy[i] = py[i];
      if (g & 4) std::swap(ux[i], uy[i]);
      if (g & 1) ux[i] = -ux[i];
      if (g & 2) uy[i] = -uy[i];
      if (ux[i] < lx || (ux[i] == lx && uy[i] < ly)) { lx = ux[i]; ly = uy[i]; }
    }
    for (int o = 0; o < (side ? m : 1); o++) {        // on a cell every site may come first
      int qx[8], qy[8], order[8];
      for (int i = 0; i < m; i++) {
        qx[i] = side ? wrap(ux[i] - ux[o]) : ux[i] - lx;
        qy[i] = side ? wrap_y(uy[i] - uy[o]) : uy[i] - ly + 16;
        if (qx[i] > 31 || qy[i] < 0 || qy[i] > 31) { fprintf(stderr, "product too wide\n"); abort(); }
        int j = i;
        for (; j && (qx[order[j - 1]] << 5 | qy[order[j - 1]]) > (qx[i] << 5 | qy[i]); j--) order[j] = order[j - 1];
        order[j] = i;
      }
      for (int conj = 0; conj < 2; conj++) {
        Code code;
        code.fill(0);
        for (int j = 0; j < m; j++) {
          int i = order[j];
          code[j] = qx[i] << 9 | qy[i] << 4 | (__builtin_popcount(part[conj][i]) * 3 + __builtin_popcount(part[1 - conj][i]));
        }
        if (code > best) continue;
        if (code < best) { best = code; count = 0; }
        found[count].conj = conj;
        std::copy(order, order + 8, found[count++].order);
      }
    }
  }
  int pairs = single / 2;
  double sum[42] = {0};
  for (int f = 0; f < count; f++) {
    int sign = parity(m, part, found[f].conj, found[f].order), pattern = 0, at = 0;
    for (int kind = 0; kind < 2; kind++) {
      const u32 *p = part[kind ^ found[f].conj];
      for (int j = 0; j < m; j++) {
        u32 s = p[found[f].order[j]];
        if (__builtin_popcount(s) != 1) continue;
        // creation: up, down; annihilation: down counts as up, and up as minus down
        if (kind == 0) pattern |= (s == 1) << at;
        else { pattern |= (s == 2) << at; sign ^= s == 1; }
        at++;
      }
    }
    const double *row = &table[pairs][size_t(pattern) * CATALAN[pairs]];
    for (int b = 0; b < CATALAN[pairs]; b++) sum[b] += sign ? -row[b] : row[b];
  }
  Key name = 0;
  for (int j = 0; j < 8; j++) name = name << 14 | best[j];
  for (int b = 0; b < CATALAN[pairs]; b++) {
    if (sum[b] == 0) continue;
    out.push_back({index(name << 6 | Key(b)), sum[b] * double(x.v) / count});
  }
  return true;
}

}  // namespace

extern "C" {

// Spin tables for 0 to 5 pairs, the cell, and a fresh list of moments (number 0 is the mean of 1).
void words_reset(const double *t, int width, int height) {
  side = width; high = height;
  for (int m = 0; m < PAIRS; m++) {
    size_t n = (size_t(1) << (2 * m)) * CATALAN[m];
    table[m].assign(t, t + n);
    t += n;
  }
  number.clear(); names.clear(); closed = false;
  number.emplace(Key(0), 0); names.push_back(0);
}

// Gives the memory of the list back, when the relaxation is built.
void words_free() { decltype(number)().swap(number); decltype(names)().swap(names); malloc_trim(0); }

i64 words_count() { return names.size(); }

// Sites (dx, dy, creation count, annihilation count) and ballot number of each moment.
void words_names(int32_t *out) {
  for (Key k : names) {
    out[32] = int(k & 63);
    k >>= 6;
    for (int j = 7; j >= 0; j--, k >>= 14) {
      int c = int(k & 0x3fff);
      out[4 * j] = c >> 9; out[4 * j + 1] = c ? (c >> 4 & 31) - (side ? 0 : 16) : 0; out[4 * j + 2] = (c & 15) / 3; out[4 * j + 3] = (c & 15) % 3;
    }
    out += 33;
  }
}

// Row i: mean of (left polynomial)' (right polynomial moved by shift). Polynomials are ranges of words.
// A product that `expect` cannot handle gives the entry (-1). Returns the number of entries, or -1 if `cap` is too small.
i64 words_run(i64 rows, const int32_t *left, const int32_t *right, const int32_t *shift, const int32_t *start,
              const int32_t *coef, const int32_t *length, const int8_t *ops, i64 cap, i64 *row_out, int32_t *key_out, double *val_out) {
  i64 total = 0;
  std::vector<Term> sum, part;
  Result r;
  for (i64 i = 0; i < rows; i++) {
    int site[16][2], n = 0;
    auto place = [&](int x, int y) {
      x = wrap(x); y = wrap_y(y);
      for (int j = 0; j < n; j++) if (site[j][0] == x && site[j][1] == y) return j;
      if (n == 16) { fprintf(stderr, "too many sites\n"); abort(); }
      site[n][0] = x; site[n][1] = y;
      return n++;
    };
    sum.clear();
    for (int u = start[left[i]]; u < start[left[i] + 1]; u++)
      for (int v = start[right[i]]; v < start[right[i] + 1]; v++) {
        part.assign(1, Term{0, 0, i64(coef[u]) * coef[v]});
        for (int j = length[u] - 1; j >= 0; j--) {
          const int8_t *o = ops + (size_t(u) * MOST + j) * 4;
          times(part, 2 * place(o[0], o[1]) + o[2], !o[3]);
        }
        for (int j = 0; j < length[v]; j++) {
          const int8_t *o = ops + (size_t(v) * MOST + j) * 4;
          times(part, 2 * place(o[0] + shift[2 * i], o[1] + shift[2 * i + 1]) + o[2], o[3]);
        }
        for (auto &x : part) add(sum, x.a, x.b, x.v);
      }
    r.clear();
    for (auto &x : sum) if (x.v && !expect(site, x, r)) r.push_back({-1, 1.0});
    std::sort(r.begin(), r.end());
    for (size_t j = 0; j < r.size();) {
      double v = 0;
      size_t k = j;
      for (; k < r.size() && r[k].first == r[j].first; k++) v += r[k].second;
      if (v != 0) {
        if (total == cap) return -1;
        row_out[total] = i; key_out[total] = r[j].first; val_out[total++] = v;
      }
      j = k;
    }
  }
  return total;
}

// Means of [H_part, X] for the basis moments X in `list`, in terms of the known moments. part 0: -sum c'c on nearest neighbours,
// 1: the same on diagonals, 2: sum n_up n_down. Entries as in words_run, row = place in the list; key -1: a moment that is not known.
i64 words_still(i64 rows, const int32_t *list, int part, i64 cap, i64 *row_out, int32_t *key_out, double *val_out) {
  static const int STEP[2][4][2] = {{{1, 0}, {-1, 0}, {0, 1}, {0, -1}}, {{1, 1}, {-1, 1}, {1, -1}, {-1, -1}}};
  i64 total = 0;
  closed = true;
  Result r;
  std::vector<Term> sum, prod;
  for (i64 i = 0; i < rows; i++) {
    Key k = names[list[i]];
    int number = int(k & 63), code[8], site[16][2], n = 0, m = 0, single = 0;
    k >>= 6;
    for (int j = 7; j >= 0; j--, k >>= 14) code[j] = int(k & 0x3fff);
    int c[8], a[8];
    for (int j = 0; j < 8; j++) if (code[j]) {
      site[m][0] = code[j] >> 9; site[m][1] = (code[j] >> 4 & 31) - (side ? 0 : 16);
      c[m] = (code[j] & 15) / 3; a[m] = (code[j] & 15) % 3; single += (c[m] == 1) + (a[m] == 1); m++;
    }
    n = m;
    // the ballot pattern with this number, in the order of the patterns
    int pattern = 0;
    for (int p = 0, seen = 0; p < 1 << single; p++) {
      int level = 0;
      bool ok = true;
      for (int j = 0; j < single && ok; j++) { level += p >> j & 1 ? 1 : -1; ok = level >= 0; }
      if (ok && level == 0 && seen++ == number) { pattern = p; break; }
    }
    int word[16][2], length = 0, at = 0, sign = 1;           // (mode, creation)
    for (int j = 0; j < m; j++) {
      if (c[j] == 1) { word[length][0] = 2 * j + !(pattern >> at++ & 1); word[length++][1] = 1; }
      if (c[j] == 2) for (int s = 0; s < 2; s++) { word[length][0] = 2 * j + s; word[length++][1] = 1; }
    }
    for (int j = 0; j < m; j++) {
      if (a[j] == 1) { int down = pattern >> at++ & 1; if (!down) sign = -sign; word[length][0] = 2 * j + down; word[length++][1] = 0; }
      if (a[j] == 2) for (int s = 0; s < 2; s++) { word[length][0] = 2 * j + s; word[length++][1] = 0; }
    }
    auto place = [&](int x, int y) {
      x = wrap(x); y = wrap_y(y);
      for (int j = 0; j < n; j++) if (site[j][0] == x && site[j][1] == y) return j;
      if (n == 16) { fprintf(stderr, "too many sites\n"); abort(); }
      site[n][0] = x; site[n][1] = y;
      return n++;
    };
    r.clear();
    bool good = true;
    auto both = [&](int count, const int h[4][2], int v) {   // v (h X - X h)
      for (int order = 0; order < 2; order++) {
        prod.assign(1, Term{0, 0, i64(order ? -v : v) * sign});
        if (!order) for (int j = 0; j < count; j++) times(prod, h[j][0], h[j][1]);
        for (int j = 0; j < length; j++) times(prod, word[j][0], word[j][1]);
        if (order) for (int j = 0; j < count; j++) times(prod, h[j][0], h[j][1]);
        for (auto &x : prod) add(sum, x.a, x.b, x.v);
      }
    };
    auto finish = [&]() { for (auto &x : sum) if (x.v && good) good = expect(site, x, r); };
    for (int j = 0; j < m && good; j++) {
      if (part == 2) {
        int h[4][2] = {{2 * j, 1}, {2 * j, 0}, {2 * j + 1, 1}, {2 * j + 1, 0}};
        sum.clear(); both(4, h, 1); finish();
        continue;
      }
      for (int e = 0; e < 4 && good; e++) {
        n = m;                                               // one bond at a time: at most one more site
        int o = place(site[j][0] + STEP[part][e][0], site[j][1] + STEP[part][e][1]);
        if (o < j) continue;                                 // this bond was done from its other end
        sum.clear();
        for (int s = 0; s < 2; s++) for (int turn = 0; turn < 2; turn++) {
          int h[4][2] = {{2 * (turn ? o : j) + s, 1}, {2 * (turn ? j : o) + s, 0}, {0, 0}, {0, 0}};
          both(2, h, -1);
        }
        finish();
      }
    }
    if (!good) r.assign(1, {-1, 1.0});
    std::sort(r.begin(), r.end());
    for (size_t j = 0; j < r.size();) {
      double v = 0;
      size_t l = j;
      for (; l < r.size() && r[l].first == r[j].first; l++) v += r[l].second;
      if (v != 0 || r[j].first < 0) {
        if (total == cap) { closed = false; return -1; }
        row_out[total] = i; key_out[total] = r[j].first; val_out[total++] = v;
      }
      j = l;
    }
  }
  closed = false;
  return total;
}
}
