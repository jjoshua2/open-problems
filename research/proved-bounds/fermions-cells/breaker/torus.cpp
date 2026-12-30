// Referee's complete expansion of a certificate's identity on one torus (or the infinite lattice, products in a box of at most 12 x 12).
//   E_site - sum lam_m (row m as an operator) - sum_ijr Z_ij(r) O_i' T_r O_j  ->  constant + sum_m r_m y_m.
// Own normal ordering, own classes: ALL images under translations of the torus, 4 or 8 point operations, conjugation; spin average by the
// non-crossing pairings (as in ../../fermions-wide/breaker/expand.cpp). Nothing from words.cpp. Long double sums. Usage: torus in.bin [entry to disturb]
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <unordered_map>
#include <vector>
#include <algorithm>
#include <cmath>
using namespace std;
typedef uint64_t u64;
struct U {                                 // 320 bits: cells of up to 160 sites, or a box of 12 x 12
  u64 w[5];
  U(u64 a = 0) : w{a, 0, 0, 0, 0} {}
  explicit operator bool() const { return w[0] | w[1] | w[2] | w[3] | w[4]; }
  bool operator==(const U &b) const { return w[0] == b.w[0] && w[1] == b.w[1] && w[2] == b.w[2] && w[3] == b.w[3] && w[4] == b.w[4]; }
  bool operator<(const U &b) const { for (int i = 4; i >= 0; i--) if (w[i] != b.w[i]) return w[i] < b.w[i]; return false; }
  U operator~() const { U r; for (int i = 0; i < 5; i++) r.w[i] = ~w[i]; return r; }
  U operator&(const U &b) const { U r; for (int i = 0; i < 5; i++) r.w[i] = w[i] & b.w[i]; return r; }
  U operator|(const U &b) const { U r; for (int i = 0; i < 5; i++) r.w[i] = w[i] | b.w[i]; return r; }
  U operator<<(int n) const { U r; for (int i = 4; i >= 0; i--) { int j = i - n / 64, s = n % 64; r.w[i] = j < 0 ? 0 : w[j] << s | (s && j ? w[j - 1] >> (64 - s) : 0); } return r; }
  U operator>>(int n) const { U r; for (int i = 0; i < 5; i++) { int j = i + n / 64, s = n % 64; r.w[i] = j > 4 ? 0 : w[j] >> s | (s && j < 4 ? w[j + 1] << (64 - s) : 0); } return r; }
};
static u64 mix(const U &k) { u64 h = 0; for (int i = 0; i < 5; i++) { h = (h ^ k.w[i]) * 0x9E3779B97F4A7C15ull; h ^= h >> 29; } return h; } typedef int64_t i64; typedef long double D;
struct Op { int x, y, s, d; }; struct Word { int c; vector<Op> o; }; typedef vector<Word> Poly;
static FILE *f;
template <class T> static T rd() { T v; if (fread(&v, sizeof v, 1, f) != 1) { fprintf(stderr, "short file\n"); exit(3); } return v; }
static int R32() { return rd<int>(); }
static int Lx, Ly, H, G;
struct Hash { size_t operator()(U k) const { return mix(k); } };
struct Class { int m; size_t at; };
static unordered_map<U, Class, Hash> classes; static vector<D> acc;
static long words = 0; static int unpaired = 0, most = 0;
struct Hit { size_t at; int sign; };
struct Place { U c, a; bool ok = false; vector<Hit> h; };
static vector<Place> cache(1 << 20);
static int pc(const U &x) { int n = 0; for (u64 v : x.w) n += __builtin_popcountll(v); return n; }
static int low(const U &x) { for (int i = 0; i < 5; i++) if (x.w[i]) return 64 * i + __builtin_ctzll(x.w[i]); return 320; }
static U drop(U x) { for (u64 &v : x.w) if (v) { v &= v - 1; break; } return x; }
static int mod(int a, int b) { return ((a % b) + b) % b; }
static const Place &where(U c, U a) {
  Place &P = cache[(mix(c) * 0x8CB92BA72F3D8DD7ull + mix(a)) >> 44];
  if (P.ok && P.c == c && P.a == a) return P;
  P.ok = true; P.c = c; P.a = a; P.h.clear();
  int x[2][16], y[2][16], s[2][16], n[2] = {0, 0}, sz = 0;
  for (int d = 0; d < 2; d++) for (U z = d ? a : c; z; z = drop(z)) { int b = low(z), i = n[d]++; x[d][i] = b / 2 / H; y[d][i] = b / 2 % H; s[d][i] = b & 1; sz += (d ? -1 : 1) * (b & 1); }
  if (n[0] != n[1] || sz) return P;
  int k = n[0];
  struct Im { int g, conj, ox, oy; }; static vector<Im> hit; hit.clear();
  U best = ~U();
  auto turn = [](int g, int px, int py, int &qx, int &qy) { if (g & 4) swap(px, py); qx = g & 1 ? -px : px; qy = g & 2 ? -py : py; };
  auto pos = [&](int qx, int qy, int ox, int oy) { return Lx ? mod(qx - ox, Lx) * Ly + mod(qy - oy, Ly) : (qx - ox) * H + qy - oy; };
  for (int g = 0; g < G; g++) {
    int qx[2][16], qy[2][16]; vector<pair<int,int>> org;
    int mx = 99, my = 99, Mx = -99, My = -99;
    for (int d = 0; d < 2; d++) for (int i = 0; i < k; i++) { turn(g, x[d][i], y[d][i], qx[d][i], qy[d][i]); mx = min(mx, qx[d][i]); my = min(my, qy[d][i]); Mx = max(Mx, qx[d][i]); My = max(My, qy[d][i]);
      org.push_back({qx[d][i], qy[d][i]}); }
    if (!Lx) { if (k) most = max(most, max(Mx - mx, My - my) + 1); org.assign(1, {mx, my}); }
    else { sort(org.begin(), org.end()); org.erase(unique(org.begin(), org.end()), org.end()); if (!k) org.assign(1, {0, 0}); }
    for (auto &o : org) for (int conj = 0; conj < 2; conj++) {
      int code[32], m = 0;
      for (int d = 0; d < 2; d++) for (int i = 0; i < k; i++) {
        int p = pos(qx[d][i], qy[d][i], o.first, o.second), v = (d ^ conj) ? 1 : 3, j = 0;
        for (; j < m; j++) if (code[j] >> 4 == p) { code[j] += v; break; }
        if (j == m) code[m++] = p << 4 | v;
      }
      if (m > 12) { fprintf(stderr, "too many sites\n"); exit(5); }
      sort(code, code + m); U key = 0; for (int j = 0; j < m; j++) key = key << 12 | U(code[j]);
      if (key < best) { best = key; hit.clear(); }
      if (key == best) hit.push_back({g, conj, o.first, o.second});
    }
  }
  auto it = classes.find(best);
  if (it == classes.end()) {
    int m = 0; for (U z = best; z; z = z >> 12) { int v = int(z.w[0] & 15); m += (v / 3 == 1) + (v % 3 == 1); }
    if (m > 10) { fprintf(stderr, "more than ten unpaired spins\n"); exit(5); }
    unpaired = max(unpaired, m);
    it = classes.emplace(best, Class{m, acc.size()}).first; acc.resize(acc.size() + (size_t(1) << m), 0);
  }
  for (auto &h : hit) {
    int pattern = 0, at = 0, sg = 1;
    for (int kind = 0; kind < 2; kind++) {
      int d = kind ^ h.conj, ps[16];
      for (int i = 0; i < k; i++) { int qx, qy; turn(h.g, x[d][i], y[d][i], qx, qy); ps[i] = pos(qx, qy, h.ox, h.oy) * 2 + s[d][i]; }
      for (int i = 0; i < k; i++) for (int j = i + 1; j < k; j++) if (ps[i] > ps[j]) { swap(ps[i], ps[j]); sg = -sg; }
      for (int i = 0; i < k; i++) {
        if ((i && ps[i - 1] / 2 == ps[i] / 2) || (i + 1 < k && ps[i + 1] / 2 == ps[i] / 2)) continue;
        int spin = ps[i] & 1;
        if (kind == 0) pattern |= spin << at; else { pattern |= !spin << at; if (!spin) sg = -sg; }
        at++;
      }
    }
    P.h.push_back({it->second.at + size_t(pattern), sg});
  }
  return P;
}
struct Term { U c, a; i64 v; };
struct Sum { vector<Term> t, u;
  void add(U c, U a, i64 v) { for (auto &x : u) if (x.c == c && x.a == a) { x.v += v; return; } u.push_back({c, a, v}); }
  void right(int bit, int create) { U b = U(1) << bit; u.clear();
    for (auto &x : t) {
      if (create) { if (!(x.c & b)) add(x.c | b, x.a, (pc(x.a) + pc(x.c >> bit >> 1)) & 1 ? -x.v : x.v);
        if (x.a & b) add(x.c, x.a & ~b, pc(x.a >> bit >> 1) & 1 ? -x.v : x.v);
      } else if (!(x.a & b)) add(x.c, x.a | b, pc(x.a >> bit >> 1) & 1 ? -x.v : x.v); }
    t.swap(u); } };
int main(int argc, char **argv) {
  f = fopen(argv[1], "rb"); long disturb = argc > 2 ? atol(argv[2]) : -1;
  Lx = R32(); Ly = R32(); H = Lx ? Ly : 12; G = Lx == Ly ? 8 : 4; if (Lx * Ly > 160) exit(6);
  int nb = R32(); long entries = 0, terms = 0; Sum S, total;
  auto poly = [&]() { Poly p(R32()); for (auto &w : p) { w.c = R32(); w.o.resize(R32()); for (auto &o : w.o) { o.x = R32(); o.y = R32(); o.s = R32(); o.d = R32(); } } return p; };
  auto store = [&](U c, U a, D v) { if (v == 0) return; const Place &P = where(c, a); words++; for (auto &h : P.h) acc[h.at] += v * h.sign / D(P.h.size()); };
  int mx, my;
  auto bit = [&](int x, int y, int s) { if (Lx) { x = mod(x, Lx); y = mod(y, Ly); } else { x -= mx; y -= my; if (x < 0 || y < 0 || x >= H || y >= H) { fprintf(stderr, "outside of 12 x 12\n"); exit(4); } } return (x * H + y) * 2 + s; };
  where(0, 0);
  for (int b = 0; b < nb; b++) {
    vector<Poly> P(R32()); for (auto &p : P) p = poly();
    int ne = R32();
    for (int e = 0; e < ne; e++, entries++) {
      int i = R32(), j = R32(), rx = R32(), ry = R32(); D z = rd<double>(); if (entries == disturb) z *= 1 + 1e-6L;
      mx = my = 99;
      for (auto &u : P[i]) for (auto &o : u.o) { mx = min(mx, o.x); my = min(my, o.y); }
      for (auto &u : P[j]) for (auto &o : u.o) { mx = min(mx, o.x + rx); my = min(my, o.y + ry); }
      total.u.clear();
      for (auto &u : P[i]) for (auto &v : P[j]) {
        S.t.assign(1, Term{0, 0, i64(u.c) * v.c});
        for (int l = int(u.o.size()) - 1; l >= 0; l--) S.right(bit(u.o[l].x, u.o[l].y, u.o[l].s), !u.o[l].d);
        for (auto &o : v.o) S.right(bit(o.x + rx, o.y + ry, o.s), o.d);
        for (auto &x : S.t) total.add(x.c, x.a, x.v);
      }
      for (auto &x : total.u) store(x.c, x.a, x.v * z);
    }
    fprintf(stderr, "block %d: %ld entries, %ld words, %zu classes, largest box %d\n", b, entries, words, classes.size(), most);
  }
  size_t before = classes.size(); int box = most;
  int nl = R32();
  for (int e = 0; e < nl; e++) {
    Poly p = poly(); D c = rd<double>(); total.u.clear(); mx = my = 99;
    for (auto &u : p) for (auto &o : u.o) { mx = min(mx, o.x); my = min(my, o.y); }
    for (auto &u : p) { S.t.assign(1, Term{0, 0, u.c}); for (auto &o : u.o) S.right(bit(o.x, o.y, o.s), o.d); for (auto &x : S.t) total.add(x.c, x.a, x.v); terms++; }
    for (auto &x : total.u) store(x.c, x.a, x.v * c);
  }
  vector<vector<int>> N(6), Mi(6); vector<int> cat(6);
  for (int q = 0; q < 6; q++) { cat[q] = R32(); N[q].resize(size_t(cat[q]) << (2 * q)); for (auto &x : N[q]) x = R32(); Mi[q].resize(cat[q] * cat[q]); for (auto &x : Mi[q]) x = R32(); }
  D left = 0, big = 0, constant = 0; long moments = 0;
  for (auto &c : classes) { int q = c.second.m / 2, C = cat[q]; moments += C;
    vector<D> u(C, 0), r(C, 0);
    for (int b = 0; b < C; b++) for (int p = 0; p < 1 << (2 * q); p++) if (N[q][size_t(b) << (2 * q) | p]) u[b] += acc[c.second.at + p] * N[q][size_t(b) << (2 * q) | p];
    for (int p = 0; p < C; p++) for (int b = 0; b < C; b++) r[p] += u[b] * Mi[q][p * C + b];
    if (!c.first) { constant = r[0]; continue; }
    for (D x : r) { left += fabsl(x); big = max(big, fabsl(x)); } }
  printf("torus %dx%d entries %ld words %ld linear terms %d (%ld words) classes %zu (%zu before the linear terms) moments %ld unpaired %d box %d\n", Lx, Ly, entries, words, nl, terms, classes.size(), before, moments, unpaired, box);
  printf("constant %.15Lf left %.6Le largest %.3Le\n", constant, left, big);
}
