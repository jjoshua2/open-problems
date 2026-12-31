// Exact expansion of sum c_ij O_i' O_j on the infinite square lattice in matching moments, with 128-bit integers.
// Built on the operators of states.cpp (NW = 1: at most six different sites per product, renamed 0..5).
// A moment is a set of disjoint pairs of sites, each pair with its own axis; moments that a translation or one of the eight
// point operations carries into each other are one number. |moment| <= 1 because it is the mean of a Pauli word.
#define NW 1
#include "states.cpp"
#include <array>
#include <unordered_map>
typedef __int128 i128;
static std::unordered_map<uint64_t, i128> total;
typedef std::vector<std::pair<std::vector<int>, long>> Table;   // matchings on local sites (pairs in a row) and integer values

static void pair_up(std::vector<int> left, const std::vector<int> &axis, std::vector<int> &done, long v, std::map<std::vector<int>, long> &out) {
  if (left.empty()) {
    std::vector<std::pair<int, int>> p;
    for (size_t i = 0; i < done.size(); i += 2) p.push_back({done[i], done[i + 1]});
    std::sort(p.begin(), p.end());
    std::vector<int> k;
    for (auto &e : p) { k.push_back(e.first); k.push_back(e.second); }
    out[k] += v;
    return;
  }
  int a = left[0];
  for (size_t j = 1; j < left.size(); j++) {
    if (axis[left[j]] != axis[a]) continue;
    std::vector<int> rest;
    for (size_t i = 1; i < left.size(); i++) if (i != j) rest.push_back(left[i]);
    done.push_back(a); done.push_back(left[j]);
    pair_up(rest, axis, done, v, out);
    done.pop_back(); done.pop_back();
  }
}
static Table reduce(const Op &o) {
  std::map<std::vector<int>, long> out;
  for (auto &w : o) {
    if (w.p & 1) continue;
    std::vector<int> on, axis(64, 0);
    int n[4] = {0, 0, 0, 0};
    for (int s = 0; s < 64; s++) if (w.x.has(s) || w.z.has(s)) { on.push_back(s); axis[s] = w.x.has(s) ? (w.z.has(s) ? 2 : 1) : 3; n[axis[s]]++; }
    if ((n[1] | n[2] | n[3]) & 1) continue;
    if (on.size() > 6) { fprintf(stderr, "more than six spins\n"); abort(); }
    long v = long(w.c) * (w.p == 2 ? -1 : 1);
    if (double(long(w.c)) != w.c) abort();
    std::vector<int> done;
    pair_up(on, axis, done, v, out);
  }
  Table t;
  for (auto &e : out) if (e.second) t.push_back(e);
  return t;
}
static uint64_t name(const std::vector<std::array<int, 2>> &at, const std::vector<int> &m) {
  uint64_t best = ~0ull;
  if (m.empty()) return 0;
  for (int h = 0; h < 8; h++) {
    int X[6], Y[6], lx = 1 << 20, ly = 1 << 20;
    for (size_t i = 0; i < m.size(); i++) {
      int x = at[m[i]][0], y = at[m[i]][1];
      if (h & 1) x = -x; if (h & 2) y = -y; if (h & 4) std::swap(x, y);
      X[i] = x; Y[i] = y; lx = std::min(lx, x); ly = std::min(ly, y);
    }
    uint64_t e[3]; int k = m.size() / 2;
    for (int i = 0; i < k; i++) {
      int dx[2] = {X[2 * i] - lx, X[2 * i + 1] - lx}, dy[2] = {Y[2 * i] - ly, Y[2 * i + 1] - ly};
      if (dx[0] > 31 || dx[1] > 31 || dy[0] > 31 || dy[1] > 31) abort();
      uint64_t a = dx[0] << 5 | dy[0], b = dx[1] << 5 | dy[1];
      e[i] = std::min(a, b) << 10 | std::max(a, b);
    }
    std::sort(e, e + k);
    uint64_t v = 1;                                     // a leading 1 keeps different numbers of pairs apart
    for (int i = 0; i < k; i++) v = v << 20 | e[i];
    best = std::min(best, v);
  }
  return best;
}
extern "C" {
void plane_reset() { total.clear(); }
// xy: coordinates of the sites of each operator (3 sites, 2 numbers each), len: number of sites
void plane_add(long m, const int *ti, const int *li, const int *xi, const int *tj, const int *lj, const int *xj, const int64_t *c) {
  static std::map<std::array<int, 5>, Table> cache;
  for (long q = 0; q < m; q++) {
    std::vector<std::array<int, 2>> at;
    int a[5] = {0}, b[5] = {0}, pattern = 0;
    for (int k = 0; k < li[q]; k++) { a[k] = k; at.push_back({xi[6 * q + 2 * k], xi[6 * q + 2 * k + 1]}); }
    for (int k = 0; k < lj[q]; k++) {
      std::array<int, 2> p{xj[6 * q + 2 * k], xj[6 * q + 2 * k + 1]};
      int f = -1;
      for (int i = 0; i < li[q]; i++) if (at[i] == p) f = i;
      if (f < 0) { f = at.size(); at.push_back(p); }
      b[k] = f; pattern = pattern * 8 + f;
    }
    std::array<int, 5> id{ti[q], tj[q], li[q], lj[q], pattern};
    auto it = cache.find(id);
    if (it == cache.end()) it = cache.emplace(id, reduce(times(dagger(make(ti[q], a)), make(tj[q], b)))).first;
    for (auto &e : it->second) total[name(at, e.first)] += i128(e.second) * c[q];
  }
}
// c <[H, i X_a Y_b Z_c]> / 2 with H = sum over all edges of sigma.sigma; the triple has all its neighbours
void plane_stationary(const int *xy, int64_t c) {
  std::vector<std::array<int, 2>> at;
  for (int k = 0; k < 3; k++) at.push_back({xy[2 * k], xy[2 * k + 1]});
  const int D[4][2] = {{1, 0}, {-1, 0}, {0, 1}, {0, -1}};
  std::vector<Bond> H;
  for (int k = 0; k < 3; k++) for (auto &d : D) {
    std::array<int, 2> p{at[k][0] + d[0], at[k][1] + d[1]};
    int f = -1;
    for (size_t i = 0; i < at.size(); i++) if (at[i] == p) f = i;
    if (f < 0) { f = at.size(); at.push_back(p); }
    bool seen = false;
    for (auto &b : H) seen |= (b.a == k && b.b == f) || (b.a == f && b.b == k);
    if (!seen) H.push_back({k, f, 1.0});
  }
  Op o = {put(put(put(one(1, 1), 0, 1), 1, 2), 2, 3)};
  Op w = commute(H, o);
  for (auto &e : w) e.c /= 2;
  for (auto &e : reduce(w)) total[name(at, e.first)] += i128(e.second) * c;
}
// constant, coefficient of the nearest-neighbour moment, sum of the sizes of all others (as high and low halves)
long plane_result(int64_t *hi, uint64_t *lo) {
  std::vector<std::array<int, 2>> at = {{0, 0}, {0, 1}};
  uint64_t nn = name(at, {0, 1});
  i128 r[3] = {total[0], total[nn], 0};
  for (auto &e : total) if (e.first != 0 && e.first != nn) r[2] += e.second < 0 ? -e.second : e.second;
  for (int i = 0; i < 3; i++) { hi[i] = int64_t(r[i] >> 64); lo[i] = uint64_t(r[i]); }
  return total.size();
}
}
