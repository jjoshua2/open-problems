// Referee's exact expansion of the certificates' identity (own normal ordering, own reduction; nothing taken from words.cpp or relax.py).
//
// W_k = E_site - density term - sum Z^k_ij(r) (O_i - m_i)' T_r (O_j - m_j) - alpha - 2 beta.(O - m) - sum lam_X [H, X]        k = certificate
// All numbers are integers: Z, beta, lam are multiples of 2^-60, m of 2^-12, results are multiples of 2^-88, sums run in 128-bit integers.
// A word is a set of creation and a set of annihilation modes in a W x W window. Words are averaged over the 8 point operations, hermitian conjugation and
// translations: the image with the smallest site code is taken; ties are averaged. The spins that stand alone on their site form an invariant tensor T(p),
// p = pattern of spins 1/2 (c_down, -c_up transform like up, down). T lies in the span of the non-crossing singlet pairings N_b. So
//   sum_p v_p T(p) = sum_b t_b u_b,  u_b = sum_p v_p N_b(p),  t = M^-1 T(ballot patterns), M = N on the ballot patterns (integer inverse),
// and |T| <= 1 bounds what is left by the sum of |r|, r = M^-1 u.   Usage: expand in.bin
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <unordered_map>
#include <vector>
#include <algorithm>
#include <string>
using namespace std;
typedef unsigned __int128 U; typedef __int128 I; typedef uint64_t u64; typedef int64_t i64;
struct Op { int x, y, s, d; };
struct Word { int c; vector<Op> o; };
typedef vector<Word> Poly;
static FILE *f;
static int R32() { int v; if (fread(&v, 4, 1, f) != 1) { fprintf(stderr, "short file\n"); exit(3); } return v; }
static i64 R64() { i64 v; if (fread(&v, 8, 1, f) != 1) { fprintf(stderr, "short file\n"); exit(3); } return v; }
static int K;
struct Hash { size_t operator()(U k) const { u64 a = u64(k) * 0x9E3779B97F4A7C15ull ^ u64(k >> 64) * 0xC2B2AE3D27D4EB4Full; return a ^ a >> 31; } };
struct Class { int m; size_t at; };
static unordered_map<U, Class, Hash> classes;
static vector<I> acc;                                  // [at + pattern * K + k]
static long words = 0; static int most = 0, unpaired = 0;
struct Hit { size_t at; int sign; };                   // where a word goes
struct Place { U c, a; int n; Hit h[16]; };
static vector<Place> cache(1 << 18);
static int pc(U x) { return __builtin_popcountll(u64(x)) + __builtin_popcountll(u64(x >> 64)); }
static int low(U x) { return u64(x) ? __builtin_ctzll(u64(x)) : 64 + __builtin_ctzll(u64(x >> 64)); }

// where the word (modes c, a in a window of width w) goes; empty if its mean vanishes
static const Place &where(U c, U a, int w) {
  Place &P = cache[(u64(c) * 0x9E3779B97F4A7C15ull + u64(c >> 64) * 0x8CB92BA72F3D8DD7ull + u64(a) * 0xC2B2AE3D27D4EB4Full + u64(a >> 64) * 0xD6E8FEB86659FD93ull + w) >> 46];
  if (P.c == c && P.a == (a | U(w) << 120) && P.n >= 0) return P;
  P.c = c; P.a = a | U(w) << 120; P.n = 0;
  int x[2][24], y[2][24], s[2][24], n[2] = {0, 0}, sz = 0;
  for (int d = 0; d < 2; d++) for (U z = d ? a : c; z; z &= z - 1) { int b = low(z), i = n[d]++; x[d][i] = b / 2 / w; y[d][i] = b / 2 % w; s[d][i] = b & 1; sz += (d ? -1 : 1) * (b & 1); }
  if (n[0] != n[1] || sz) return P;
  int k = n[0];
  U best = ~U(0);
  struct Im { int g, conj, mx, my; } hit[16]; int hits = 0;
  auto turn = [](int g, int px, int py, int &qx, int &qy) { if (g & 4) swap(px, py); qx = g & 1 ? -px : px; qy = g & 2 ? -py : py; };
  for (int g = 0; g < 8; g++) {
    int mx = 99, my = 99, Mx = -99, My = -99;
    int qx[2][24], qy[2][24];
    for (int d = 0; d < 2; d++) for (int i = 0; i < k; i++) { turn(g, x[d][i], y[d][i], qx[d][i], qy[d][i]); mx = min(mx, qx[d][i]); my = min(my, qy[d][i]); Mx = max(Mx, qx[d][i]); My = max(My, qy[d][i]); }
    if (k) { most = max(most, max(Mx - mx, My - my) + 1); if (Mx - mx > 4 || My - my > 4) { fprintf(stderr, "word outside of 5 x 5\n"); exit(4); } }
    for (int conj = 0; conj < 2; conj++) {
      U code = 0;
      for (int d = 0; d < 2; d++) for (int i = 0; i < k; i++) code += U((d ^ conj) ? 1 : 3) << (4 * ((qx[d][i] - mx) * 5 + qy[d][i] - my));
      if (code < best) { best = code; hits = 0; }
      if (code == best) hit[hits++] = {g, conj, mx, my};
    }
  }
  int m = 0;
  for (U z = best; z; z >>= 4) { int v = int(z & 15); m += (v / 3 == 1) + (v % 3 == 1); }
  auto it = classes.find(best);
  if (it == classes.end()) {
    if (m > 10) { fprintf(stderr, "more than ten unpaired spins\n"); exit(5); }
    unpaired = max(unpaired, m);
    it = classes.emplace(best, Class{m, acc.size()}).first; acc.resize(acc.size() + (size_t(K) << m), 0);
  }
  for (int h = 0; h < hits; h++) {
    int pattern = 0, at = 0, sg = 1;
    for (int kind = 0; kind < 2; kind++) {              // kind 0: creation operators of the image
      int d = kind ^ hit[h].conj, pos[24];
      for (int i = 0; i < k; i++) { int qx, qy; turn(hit[h].g, x[d][i], y[d][i], qx, qy); pos[i] = ((qx - hit[h].mx) * 5 + qy - hit[h].my) * 2 + s[d][i]; }
      for (int i = 0; i < k; i++) for (int j = i + 1; j < k; j++) if (pos[i] > pos[j]) { swap(pos[i], pos[j]); sg = -sg; }   // exchange sort: every exchange of two
      for (int i = 0; i < k; i++) {                                                                                         // operators costs one sign
        if ((i && pos[i - 1] / 2 == pos[i] / 2) || (i + 1 < k && pos[i + 1] / 2 == pos[i] / 2)) continue;
        int spin = pos[i] & 1;
        if (kind == 0) pattern |= spin << at; else { pattern |= !spin << at; if (!spin) sg = -sg; }
        at++;
      }
    }
    P.h[h] = {it->second.at + size_t(pattern) * K, sg * (16 / hits)};
  }
  P.n = hits;
  return P;
}

struct Term { U c, a; i64 v; };
struct Sum {
  vector<Term> t, u;
  void add(U c, U a, i64 v) { for (auto &x : u) if (x.c == c && x.a == a) { x.v += v; return; } u.push_back({c, a, v}); }
  void right(int bit, int create) {                    // multiply by one operator from the right
    U b = U(1) << bit; u.clear();
    for (auto &x : t) {
      if (create) {                                    // C A c' = (-1)^|A| C c' A + sum over the contraction with the same mode in A
        if (!(x.c & b)) add(x.c | b, x.a, (pc(x.a) + pc(x.c >> bit >> 1)) & 1 ? -x.v : x.v);
        if (x.a & b) add(x.c, x.a & ~b, pc(x.a >> bit >> 1) & 1 ? -x.v : x.v);
      } else if (!(x.a & b)) add(x.c, x.a | b, pc(x.a >> bit >> 1) & 1 ? -x.v : x.v);
    }
    t.swap(u);
  }
};

int main(int argc, char **argv) {
  f = fopen(argv[1], "rb"); K = R32();
  for (auto &p : cache) p.n = -1;
  auto poly = [&]() { Poly p(R32()); for (auto &w : p) { w.c = R32(); w.o.resize(R32()); for (auto &o : w.o) { o.x = R32(); o.y = R32(); o.s = R32(); o.d = R32(); } } return p; };
  auto store = [&](U c, U a, int w, i64 v, const i64 *z, int shift) {
    if (!v) return;
    const Place &P = where(c, a, w); words++;
    for (int h = 0; h < P.n; h++) { I *q = &acc[P.h[h].at]; i64 e = v * P.h[h].sign; for (int k = 0; k < K; k++) q[k] += I(z[k]) * e << shift; }
  };
  int nb = R32(); long entries = 0;
  Sum S, total;
  for (int b = 0; b < nb; b++) {
    vector<Poly> P(R32()); for (auto &p : P) p = poly();
    int one = R32(); vector<int> m(P.size(), 0); if (one) for (auto &x : m) x = R32();       // means m_i in units of 2^-12
    i64 ne = R64(); vector<i64> z(K);
    for (i64 e = 0; e < ne; e++, entries++) {
      int i = R32(), j = R32(), rx = R32(), ry = R32(); for (auto &x : z) x = R64();
      int mx = 99, my = 99;
      for (auto &u : P[i]) for (auto &o : u.o) { mx = min(mx, o.x); my = min(my, o.y); }
      for (auto &u : P[j]) for (auto &o : u.o) { mx = min(mx, o.x + rx); my = min(my, o.y + ry); }
      auto bit = [&](int x, int y, int s) { x -= mx; y -= my; if (x < 0 || y < 0 || x > 4 || y > 4) { fprintf(stderr, "entry outside of 5 x 5\n"); exit(4); } return (x * 5 + y) * 2 + s; };
      total.u.clear();
      for (auto &u : P[i]) for (auto &v : P[j]) {
        S.t.assign(1, Term{0, 0, i64(u.c) * v.c});
        for (int l = int(u.o.size()) - 1; l >= 0; l--) S.right(bit(u.o[l].x, u.o[l].y, u.o[l].s), !u.o[l].d);        // (abc)' = c'b'a'
        for (auto &o : v.o) S.right(bit(o.x + rx, o.y + ry, o.s), o.d);
        for (auto &x : S.t) total.add(x.c, x.a, x.v);
      }
      for (auto &x : total.u) store(x.c, x.a, 5, x.v, z.data(), 24);
      if (one) {
        for (int side = 0; side < 2; side++) {          // - m_j O_i' - m_i O_j
          for (auto &u : P[side ? j : i]) {
            S.t.assign(1, Term{0, 0, -i64(u.c) * m[side ? i : j]});
            int sx = side ? rx : 0, sy = side ? ry : 0;
            if (side) for (auto &o : u.o) S.right(bit(o.x + sx, o.y + sy, o.s), o.d);
            else for (int l = int(u.o.size()) - 1; l >= 0; l--) S.right(bit(u.o[l].x, u.o[l].y, u.o[l].s), !u.o[l].d);
            for (auto &x : S.t) store(x.c, x.a, 5, x.v, z.data(), 12);
          }
        }
        const Place &O = where(0, 0, 5);
        for (int h = 0; h < O.n; h++) for (int k = 0; k < K; k++) acc[O.h[h].at + k] += I(z[k]) * (i64(m[i]) * m[j] * O.h[h].sign);
      }
    }
    fprintf(stderr, "block %d: %ld entries so far, %ld words, %zu classes\n", b, entries, words, classes.size());
  }
  i64 nl = R64(); vector<i64> z(K);
  for (i64 e = 0; e < nl; e++) {                       // linear terms: a polynomial, a shift of the scale, one number for each certificate
    Poly p = poly(); int shift = R32(); for (auto &x : z) x = R64();
    int mx = 99, my = 99; for (auto &u : p) for (auto &o : u.o) { mx = min(mx, o.x); my = min(my, o.y); }
    total.u.clear();
    for (auto &u : p) {
      S.t.assign(1, Term{0, 0, u.c});
      for (auto &o : u.o) { if (o.x - mx > 6 || o.y - my > 6) { fprintf(stderr, "linear term too wide\n"); exit(4); } S.right(((o.x - mx) * 7 + o.y - my) * 2 + o.s, o.d); }
      for (auto &x : S.t) total.add(x.c, x.a, x.v);
    }
    for (auto &x : total.u) store(x.c, x.a, 7, x.v, z.data(), shift);
  }
  // spin tables: for pairs = 0..5: number of pairings, patterns N[b][p], M^-1[p'][b]
  vector<vector<int>> N(6), Mi(6); vector<int> cat(6);
  for (int q = 0; q < 6; q++) { cat[q] = R32(); N[q].resize(size_t(cat[q]) << (2 * q)); for (auto &x : N[q]) x = R32(); Mi[q].resize(cat[q] * cat[q]); for (auto &x : Mi[q]) x = R32(); }
  fclose(f);
  vector<I> left(K, 0), constant(K, 0), big(K, 0); vector<long> nz(K, 0); long moments = 0; vector<long> kinds(6, 0);
  for (auto &c : classes) {
    int q = c.second.m / 2, C = cat[q]; moments += C; kinds[q]++;
    for (int k = 0; k < K; k++) {
      vector<I> u(C, 0), r(C, 0);
      for (int b = 0; b < C; b++) for (int p = 0; p < 1 << (2 * q); p++) if (N[q][size_t(b) << (2 * q) | p]) u[b] += acc[c.second.at + size_t(p) * K + k] * N[q][size_t(b) << (2 * q) | p];
      for (int p = 0; p < C; p++) for (int b = 0; b < C; b++) r[p] += u[b] * Mi[q][p * C + b];
      if (!c.first) { constant[k] = r[0]; continue; }
      for (int p = 0; p < C; p++) { I a = r[p] < 0 ? -r[p] : r[p]; left[k] += a; big[k] = max(big[k], a); nz[k] += a != 0; }
    }
  }
  auto dec = [](I v) { string s = v < 0 ? "-" : ""; U a = v < 0 ? -U(v) : U(v); string t; do { t += char('0' + int(a % 10)); a /= 10; } while (a); reverse(t.begin(), t.end()); return s + t; };
  printf("entries %ld words %ld classes %zu moments %ld largest box %d most unpaired spins %d classes by pairs %ld %ld %ld %ld %ld %ld\n", entries, words, classes.size(), moments, most, unpaired, kinds[0], kinds[1], kinds[2], kinds[3], kinds[4], kinds[5]);
  for (int k = 0; k < K; k++) printf("certificate %d constant %s left %s largest %s nonzero %ld   (units of 2^-88: constant %.15Lf left %.6Le largest %.3Le)\n", k, dec(constant[k]).c_str(), dec(left[k]).c_str(),
                                     dec(big[k]).c_str(), nz[k], (long double)(constant[k]) / 0x1p88L, (long double)(left[k]) / 0x1p88L, (long double)(big[k]) / 0x1p88L);
}
