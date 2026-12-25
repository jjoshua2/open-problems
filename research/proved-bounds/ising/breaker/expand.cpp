// Referee's own expansion of the certificates of the 8 x 8 torus into strings of matrix units.
// Site (x, y) is bit 8 x + y. A string is three disjoint masks: P (sites with |l><r|), M (|r><l|), N (|l><l|); all other sites carry 1.
// H = -sum ZZ - h sum X with Z = |l><r| + |r><l| and X = 1 - 2 |l><l|. Commutators are formed from products only, bond by bond.
// Means are taken in a real state that is even and invariant under the 512 symmetries: a string, its transpose (P <-> M) and all images share one name.
#include <cstdint>
#include <cstring>
#include <unordered_map>
#include <vector>
using namespace std;
typedef uint64_t u;
struct S { u P, M, N; };
struct T { S s; double c; };
static int pc(u a) { return __builtin_popcountll(a); }
// a times b
static void times(const S &a, const S &b, double c, vector<T> &out) {
  // products that vanish: n -, + n, + +, - -
  if ((a.N & b.M) | (a.P & b.N) | (a.P & b.P) | (a.M & b.M)) return;
  const u A = a.P | a.M | a.N, B = b.P | b.M | b.N;
  S r;
  r.P = (a.P & ~B) | (b.P & ~A) | (a.N & b.P);          // n + = +
  r.M = (a.M & ~B) | (b.M & ~A) | (a.M & b.N);          // - n = -
  r.N = (a.N & ~B) | (b.N & ~A) | (a.N & b.N) | (a.P & b.M);   // n n = n, + - = n
  const u w = a.M & b.P;                                // - + = |r><r| = 1 - n
  for (u t = w;; t = (t - 1) & w) { S q = r; q.N |= t; out.push_back({q, pc(t) & 1 ? -c : c}); if (!t) break; }
}
static S flipped(const S &a) { return {a.M, a.P, a.N}; }   // transpose
struct Bond { u i, j; };
static vector<Bond> bonds;
static u image8[8][8][256];                                // point operation, byte, value -> mask
static bool ready = false;
static inline u ry(u m, int k) {                           // y -> y + k inside every byte
  if (!k) return m;
  const u lo = 0x0101010101010101ull * ((1u << (8 - k)) - 1);     // bits that do not wrap around
  return ((m & lo) << k) | ((m & ~lo) >> (8 - k));
}
static inline u rx(u m, int k) { return k ? (m << (8 * k)) | (m >> (64 - 8 * k)) : m; }
static inline u move(u m, int x, int y) { return rx(ry(m, y), x); }
static inline S move(const S &s, int x, int y) { return {move(s.P, x, y), move(s.M, x, y), move(s.N, x, y)}; }
static void prepare() {
  if (ready) return;
  ready = true;
  for (int p = 0; p < 8; p++) for (int b = 0; b < 8; b++) for (int v = 0; v < 256; v++) {
    u r = 0;
    for (int k = 0; k < 8; k++) if (v >> k & 1) {
      int x = b, y = k;
      if (p & 1) x = 7 - x;
      if (p & 2) y = 7 - y;
      if (p & 4) { int t = x; x = y; y = t; }
      r |= u(1) << (8 * x + y);
    }
    image8[p][b][v] = r;
  }
  for (int x = 0; x < 8; x++) for (int y = 0; y < 8; y++) {
    bonds.push_back({u(1) << (8 * x + y), u(1) << (8 * ((x + 1) % 8) + y)});
    bonds.push_back({u(1) << (8 * x + y), u(1) << (8 * x + (y + 1) % 8)});
  }
}
static inline u point(u m, int p) { u r = 0; for (int b = 0; b < 8; b++) r |= image8[p][b][m >> (8 * b) & 255]; return r; }
static S name(const S &s) {
  u bA = ~u(0), bN = ~u(0), bM = ~u(0);
  for (int p = 0; p < 8; p++) {
    const u A0 = point(s.P | s.M, p), M0 = point(s.M, p), P0 = point(s.P, p), N0 = point(s.N, p);
    for (int y = 0; y < 8; y++) {
      const u A1 = ry(A0, y), M1 = ry(M0, y), P1 = ry(P0, y), N1 = ry(N0, y);
      for (int x = 0; x < 8; x++) {
        const u A = rx(A1, x);
        if (A > bA) continue;
        const u N = rx(N1, x);
        if (A == bA && N > bN) continue;
        u M = rx(M1, x), Q = rx(P1, x);
        if (Q < M) M = Q;
        if (A < bA || N < bN || M < bM) { bA = A; bN = N; bM = M; }
      }
    }
  }
  return {bA & ~bM, bM, bN};
}
struct Hash { size_t operator()(const S &s) const { u h = s.P * 0x9E3779B97F4A7C15ull; h ^= h >> 31; h = (h + s.M) * 0xBF58476D1CE4E5B9ull; h ^= h >> 29; h = (h + s.N) * 0x94D049BB133111EBull; return h ^ (h >> 32); } };
struct Same { bool operator()(const S &a, const S &b) const { return a.P == b.P && a.M == b.M && a.N == b.N; } };
static unordered_map<S, int, Hash, Same> ids;
static vector<S> keys;
static vector<long double> sum;
static vector<double> size_, number;
static vector<S> cacheKey; static vector<int> cacheId;
static long long terms = 0, dropped = 0, named = 0;
static int find(const S &s) {
  if (cacheKey.empty()) { cacheKey.assign(size_t(1) << 22, S{~u(0), ~u(0), ~u(0)}); cacheId.assign(size_t(1) << 22, -1); }
  size_t c = Hash()(s) & ((size_t(1) << 22) - 1);
  if (Same()(cacheKey[c], s)) return cacheId[c];
  named++;
  S n = name(s);
  auto it = ids.find(n);
  int r;
  if (it != ids.end()) r = it->second;
  else { r = keys.size(); ids[n] = r; keys.push_back(n); sum.push_back(0); size_.push_back(0); number.push_back(0); }
  cacheKey[c] = s; cacheId[c] = r;
  return r;
}
static void add(const S &s, long double c) {
  terms++;
  if (pc(s.P | s.M) & 1) { dropped++; return; }             // odd under the flip of all spins: no mean
  int i = find(s);
  sum[i] += c; size_[i] += c < 0 ? -c : c; number[i]++;
}
// [H, a], appended
static void commutator(const S &a, double h, vector<T> &out) {
  const u A = a.P | a.M | a.N;
  for (auto &b : bonds) if (A & (b.i | b.j)) {
    const S zz[4] = {{b.i | b.j, 0, 0}, {b.i, b.j, 0}, {b.j, b.i, 0}, {0, b.i | b.j, 0}};
    for (auto &z : zz) { times(z, a, -1, out); times(a, z, 1, out); }
  }
  for (u t = A; t; t &= t - 1) { const S n = {0, 0, t & -t}; times(n, a, 2 * h, out); times(a, n, -2 * h, out); }
}
extern "C" {
void clear_all() { prepare(); ids.clear(); keys.clear(); sum.clear(); size_.clear(); number.clear(); cacheKey.clear(); cacheId.clear(); terms = dropped = named = 0; }
int count_keys() { return keys.size(); }
void get_stats(long long *o) { o[0] = terms; o[1] = dropped; o[2] = named; }
// X[r][a][b] with r = 8 x + y: adds  factor * sum X_ab(r) <a^T T_r b>  (kind 0)  or  factor * sum X_ab(r) (<a^T [H, T_r b]> + <[H, a]^T T_r b>)  (kind 1)
void add_block(int n, const u *P, const u *M, const u *N, int kind, double h, const double *X, double factor) {
  prepare();
  vector<T> out, ca; vector<vector<T>> com(n);
  vector<S> op(n);
  for (int a = 0; a < n; a++) { op[a] = {P[a], M[a], N[a]}; if (kind) commutator(op[a], h, com[a]); }
  for (int r = 0; r < 64; r++) for (int b = 0; b < n; b++) {
    const S B = move(op[b], r / 8, r % 8);
    vector<T> cb;
    if (kind) for (auto &t : com[b]) cb.push_back({move(t.s, r / 8, r % 8), t.c});
    for (int a = 0; a < n; a++) {
      const double x = X[(size_t(r) * n + a) * n + b];
      if (x == 0) continue;
      out.clear();
      if (!kind) times(flipped(op[a]), B, 1, out);
      else {
        for (auto &t : cb) times(flipped(op[a]), t.s, t.c, out);
        for (auto &t : com[a]) times(flipped(t.s), B, t.c, out);
      }
      for (auto &t : out) add(t.s, (long double)factor * x * t.c);
    }
  }
}
// adds sum_j lam_j <[H, A_j]>
void add_rows(int n, const u *P, const u *M, const u *N, double h, const double *lam) {
  prepare();
  vector<T> out;
  for (int j = 0; j < n; j++) { out.clear(); commutator({P[j], M[j], N[j]}, h, out); for (auto &t : out) add(t.s, (long double)lam[j] * t.c); }
}
void add_energy(double h, double factor) {                  // energy per site, from all 128 bonds and 64 sites
  prepare();
  for (auto &b : bonds) { add({b.i | b.j, 0, 0}, -factor / 64); add({b.i, b.j, 0}, -factor / 64); add({b.j, b.i, 0}, -factor / 64); add({0, b.i | b.j, 0}, -factor / 64); }
  for (int i = 0; i < 64; i++) add({0, 0, u(1) << i}, 2 * (long double)h * factor / 64);
  add({0, 0, 0}, -(long double)h * factor);
}
void get_keys(u *out, double *c, double *a, double *m) {
  for (size_t i = 0; i < keys.size(); i++) { out[3 * i] = keys[i].P; out[3 * i + 1] = keys[i].M; out[3 * i + 2] = keys[i].N; c[i] = double(sum[i]); a[i] = size_[i]; m[i] = number[i]; }
}
int product(const u *a, const u *b, u *out, double *c) {
  vector<T> o; times({a[0], a[1], a[2]}, {b[0], b[1], b[2]}, 1, o);
  for (size_t i = 0; i < o.size(); i++) { out[3 * i] = o[i].s.P; out[3 * i + 1] = o[i].s.M; out[3 * i + 2] = o[i].s.N; c[i] = o[i].c; }
  return o.size();
}
void canonical(int n, const u *in, u *out) { prepare(); for (int i = 0; i < n; i++) { S s = name({in[3 * i], in[3 * i + 1], in[3 * i + 2]}); out[3 * i] = s.P; out[3 * i + 1] = s.M; out[3 * i + 2] = s.N; } }
void shifted(const u *in, int x, int y, u *out) { *out = move(*in, x, y); }
}
