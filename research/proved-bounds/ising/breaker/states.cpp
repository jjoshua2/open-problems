// Referee: every term of the certificate identity on an explicit state of the 8 x 8 torus, by applying the strings to the state. No products of
// strings, no commutator rules, no expansion. Configurations are 64-bit masks of the sites in |l> (X basis).
#include <cstdint>
#include <unordered_map>
#include <vector>
#include <cstdio>
using namespace std;
typedef uint64_t u;
typedef unordered_map<u, double> State;
struct S { u P, M, N; };
static int pc(u a) { return __builtin_popcountll(a); }
static u site(int x, int y) { return u(1) << (8 * ((x + 80) % 8) + (y + 80) % 8); }
static u sym(u m, int p, int x0, int y0) {                 // image under point operation p, then the shift (x0, y0): bit by bit
  u r = 0;
  for (; m; m &= m - 1) { int b = __builtin_ctzll(m), x = b / 8, y = b % 8; if (p & 1) x = -x; if (p & 2) y = -y; if (p & 4) { int t = x; x = y; y = t; } r |= site(x + x0, y + y0); }
  return r;
}
static bool act(const S &s, u c, u &out) {                 // P: r -> l, M: l -> r, N: l stays
  if ((c & s.P) || (c & (s.M | s.N)) != (s.M | s.N)) return false;
  out = c ^ (s.P | s.M); return true;
}
static void hamilton(const State &v, double h, State &w) { // H = -sum ZZ - h sum X, Z turns r and l into each other, X = +1 on r and -1 on l
  for (auto &t : v) {
    w[t.first] += -h * (64 - 2 * pc(t.first)) * t.second;
    for (int x = 0; x < 8; x++) for (int y = 0; y < 8; y++) { w[t.first ^ site(x, y) ^ site(x + 1, y)] -= t.second; w[t.first ^ site(x, y) ^ site(x, y + 1)] -= t.second; }
  }
}
static double dot(const State &a, const State &b) { double s = 0; for (auto &t : a) { auto f = b.find(t.first); if (f != b.end()) s += t.second * f->second; } return s; }
extern "C" {
// out: energy per site, form of each block (4), sum lam <[H, A]>, sum r_m <s_m> (all averaged over the 512 symmetries)
void evaluate(int K, const u *conf, const double *amp, double h, const int *n, const int *kind, const u *const *P, const u *const *M, const u *const *N,
              const double *const *X, int rows, const u *rP, const u *rM, const u *rN, const double *lam, int nk, const u *keys, const double *coef, double *out) {
  for (int i = 0; i < 7; i++) out[i] = 0;
  u all = 0; double norm = 0;
  State psi; for (int i = 0; i < K; i++) { psi[conf[i]] += amp[i]; }
  for (auto &t : psi) { norm += t.second * t.second; all |= t.first; }
  { State w; hamilton(psi, h, w); out[0] = dot(psi, w) / norm / 64; }
  for (int p = 0; p < 8; p++) {
    State v0; for (auto &t : psi) v0[sym(t.first, p, 0, 0)] += t.second;
    State hv; hamilton(v0, h, hv);
    for (int b = 0; b < 4; b++) {
      struct E { int s, a; double v, w; };
      unordered_map<u, vector<E>> at;                      // configuration -> operators that lead there
      vector<S> op(size_t(64) * n[b]);
      for (int s = 0; s < 64; s++) for (int a = 0; a < n[b]; a++) {
        S o = {sym(P[b][a], 0, s / 8, s % 8), sym(M[b][a], 0, s / 8, s % 8), sym(N[b][a], 0, s / 8, s % 8)};
        op[size_t(s) * n[b] + a] = o;
        u c; for (auto &t : v0) if (act(o, t.first, c)) at[c].push_back({s, a, t.second, 0});
      }
      if (kind[b]) for (int s = 0; s < 64; s++) for (int a = 0; a < n[b]; a++) {      // w = H O psi - O H psi, only where some O psi lives
        const S &o = op[size_t(s) * n[b] + a];
        State ov, w; u c; for (auto &t : v0) if (act(o, t.first, c)) ov[c] += t.second;
        hamilton(ov, h, w);
        for (auto &t : hv) if (act(o, t.first, c)) w[c] -= t.second;
        for (auto &t : w) if (t.second != 0) { auto f = at.find(t.first); if (f != at.end()) f->second.push_back({s, a, 0, t.second}); }
      }
      double q = 0;
      for (auto &g : at) for (auto &e : g.second) for (auto &f : g.second) {
        const double z = kind[b] ? e.v * f.w + e.w * f.v : e.v * f.v;
        if (z == 0) continue;
        const int r = 8 * ((f.s / 8 - e.s / 8 + 8) % 8) + (f.s % 8 - e.s % 8 + 8) % 8;
        q += z * X[b][(size_t(r) * n[b] + e.a) * n[b] + f.a];
      }
      out[1 + b] += q / norm / 64 / 8;
    }
    for (int j = 0; j < rows; j++) for (int s = 0; s < 64; s++) {                      // <H psi|A psi> - <A^T psi|H psi>
      S o = {sym(rP[j], 0, s / 8, s % 8), sym(rM[j], 0, s / 8, s % 8), sym(rN[j], 0, s / 8, s % 8)}, tr = {o.M, o.P, o.N};
      double z = 0; u c;
      for (auto &t : v0) { if (act(o, t.first, c)) { auto f = hv.find(c); if (f != hv.end()) z += f->second * t.second; }
                           if (act(tr, t.first, c)) { auto f = hv.find(c); if (f != hv.end()) z -= f->second * t.second; } }
      out[5] += lam[j] * z / norm / 512;
    }
  }
  // means of the named strings: images by shifting the state instead (same average)
  vector<State> im; vector<u> cover;
  for (int p = 0; p < 8; p++) for (int s = 0; s < 64; s++) { State v; u c = 0; for (auto &t : psi) { u m = sym(t.first, p, s / 8, s % 8); v[m] += t.second; c |= m; } im.push_back(v); cover.push_back(c); }
  for (int m = 0; m < nk; m++) {
    S o = {keys[3 * m], keys[3 * m + 1], keys[3 * m + 2]}; const u any = o.P | o.M | o.N; double z = 0;
    for (size_t g = 0; g < im.size(); g++) { if (any & ~cover[g]) continue; u c; for (auto &t : im[g]) if (act(o, t.first, c)) { auto f = im[g].find(c); if (f != im[g].end()) z += f->second * t.second; } }
    out[6] += coef[m] * z / norm / 512;
  }
}
}
