// Strings of matrix units on a lattice, averaged over its symmetries.
// Basis of a site: r (spin along +x) and l (spin along -x). Letters: 1, n = |l><l|, + = |l><r|, - = |r><l|.
// X = 1 - 2n, Z = (+) + (-). A string is a pair of bit masks: hi marks + and -, lo marks n (outside hi) and - (inside hi).
// All strings are real matrices; the transpose exchanges + and -. In a real state a string and its transpose have the same mean,
// and in a state that is even under the flip of all spins only strings with an even number of + and - have a mean.
#include <cstdint>
#include <unordered_map>
#include <vector>
using namespace std;
typedef unsigned __int128 u;
struct Key { u hi, lo; bool operator==(const Key &o) const { return hi == o.hi && lo == o.lo; } };
struct Hash {
  size_t operator()(const Key &k) const {
    uint64_t h = 0;
    for (uint64_t w : {uint64_t(k.hi), uint64_t(k.hi >> 64), uint64_t(k.lo), uint64_t(k.lo >> 64)}) { h ^= w; h *= 0x9E3779B97F4A7C15ull; h ^= h >> 29; }
    return h;
  }
};
struct Term { Key k; int c; };
static int count(u a) { return __builtin_popcountll(uint64_t(a)) + __builtin_popcountll(uint64_t(a >> 64)); }
static int lowest(u a) { return uint64_t(a) ? __builtin_ctzll(uint64_t(a)) : 64 + __builtin_ctzll(uint64_t(a >> 64)); }
static Key transpose(Key k) { return {k.hi, k.lo ^ k.hi}; }
// A B, appended to out with coefficient c.  Same site: nn=n, n+=+, n-=0, +n=0, ++=0, +-=n, -n=-, -+=1-n, --=0.
static void multiply(const Key &a, const Key &b, int c, vector<Term> &out) {
  u sa = a.hi | a.lo, sb = b.hi | b.lo, both = sa & sb;
  u plusa = a.hi & ~a.lo, minusa = a.hi & a.lo, na = a.lo & ~a.hi, plusb = b.hi & ~b.lo, minusb = b.hi & b.lo, nb = b.lo & ~b.hi;
  if ((na & minusb) | (plusa & (nb | plusb)) | (minusa & minusb)) return;
  u hi = (a.hi | b.hi) & ~both, lo = (a.lo | b.lo) & ~both;
  lo |= na & nb;                                   // nn = n
  hi |= na & plusb;                                // n+ = +
  lo |= plusa & minusb;                            // +- = n
  hi |= minusa & nb; lo |= minusa & nb;            // -n = -
  u split = minusa & plusb;                        // -+ = 1 - n: sum over subsets
  u sub = 0;
  do {
    out.push_back({{hi, lo | sub}, count(sub) & 1 ? -c : c});
    sub = (sub - split) & split;
  } while (sub);
}
struct Table {
  int n, ng;
  vector<uint8_t> perm;
  unordered_map<Key, int64_t, Hash> ids, raw;
  vector<Key> keys;
  u image(u m, const uint8_t *p) const {
    u r = 0;
    for (; m; m &= m - 1) r |= u(1) << p[lowest(m)];
    return r;
  }
  int64_t id(const Key &k, bool grow) {
    auto it = raw.find(k);
    if (it != raw.end()) return it->second;
    Key best{~u(0), ~u(0)};
    for (int g = 0; g < ng; g++) {
      const uint8_t *p = &perm[size_t(g) * n];
      u hi = image(k.hi, p);
      if (hi > best.hi) continue;
      u lo = image(k.lo, p), other = lo ^ hi;
      if (other < lo) lo = other;
      if (hi < best.hi || lo < best.lo) best = {hi, lo};
    }
    int64_t r = -1;
    auto f = ids.find(best);
    if (f != ids.end()) r = f->second;
    else if (grow) { r = keys.size(); ids[best] = r; keys.push_back(best); }
    if (raw.size() < 20000000 && r >= 0) raw[k] = r;
    return r;
  }
};
static u get(const uint64_t *a) { return u(a[0]) | (u(a[1]) << 64); }
// [ZZ, A] on one bond, as a list
static void commute(u bond, const Key &a, vector<Term> &out) {
  u i = bond & -bond;
  for (u lo : {u(0), i, bond ^ i, bond}) { multiply({bond, lo}, a, 1, out); multiply(a, {bond, lo}, -1, out); }
}
extern "C" {
void *table_new(int n, int ng, const uint8_t *perm) {
  Table *t = new Table; t->n = n; t->ng = ng; t->perm.assign(perm, perm + size_t(n) * ng); t->id({0, 0}, true); return t;
}
void table_free(void *t) { delete static_cast<Table *>(t); }
int64_t table_size(void *t) { return static_cast<Table *>(t)->keys.size(); }
void table_clear(void *t) { static_cast<Table *>(t)->raw.clear(); }
void table_keys(void *v, uint64_t *out) {
  Table *t = static_cast<Table *>(v);
  for (auto &k : t->keys) { *out++ = uint64_t(k.hi); *out++ = uint64_t(k.hi >> 64); *out++ = uint64_t(k.lo); *out++ = uint64_t(k.lo >> 64); }
}
// kind 0: <A^T B>;  kind 1: (<A^T [H, B]> + <[H, A]^T B>) / 2, given times 2;  kind 2: <[H, A]>.
// H = -sum of ZZ over the bonds - h sum X.   part 0: coefficient of the bonds, part 1: coefficient of h.
// rows: hi and lo of A and B, 8 words each.  Returns the number of entries, or -1 if they do not fit.
int64_t table_run(void *v, int kind, int64_t number, const uint64_t *rows, int nbonds, const uint64_t *bonds, int grow,
                  int64_t cap, int64_t *row, int8_t *which, int64_t *key, int32_t *val) {
  Table *t = static_cast<Table *>(v);
  int64_t m = 0;
  vector<Term> out, mid;
  for (int64_t i = 0; i < number; i++) {
    const uint64_t *r = rows + 8 * i;
    Key a{get(r), get(r + 2)}, b{get(r + 4), get(r + 6)}, at = transpose(a);
    for (int part = 0; part < (kind ? 2 : 1); part++) {
      out.clear();
      if (kind == 0) multiply(at, b, 1, out);
      else if (part == 1) {                        // -h X = 2 h n + const:  [2n, A] = 2 (number of + minus number of -) A
        int ca = 2 * (count(a.hi) - 2 * count(a.hi & a.lo)), cb = 2 * (count(b.hi) - 2 * count(b.hi & b.lo));
        if (kind == 2) out.push_back({a, ca});
        else if (ca + cb) multiply(at, b, ca + cb, out);
      } else {
        u sa = a.hi | a.lo, sb = b.hi | b.lo;
        for (int k = 0; k < nbonds; k++) {
          u bond = get(bonds + 2 * k);
          if (kind == 2) { if (bond & sa) commute(bond, a, out); continue; }
          if (bond & sb) { mid.clear(); commute(bond, b, mid); for (auto &x : mid) multiply(at, x.k, x.c, out); }
          if (bond & sa) { mid.clear(); commute(bond, a, mid); for (auto &x : mid) multiply(transpose(x.k), b, x.c, out); }
        }
        for (auto &x : out) x.c = -x.c;
      }
      for (auto &x : out) {
        if (count(x.k.hi) & 1) continue;
        if (m == cap) return -1;
        row[m] = i; which[m] = part; key[m] = t->id(x.k, grow); val[m] = x.c; m++;
      }
    }
  }
  return m;
}
}
