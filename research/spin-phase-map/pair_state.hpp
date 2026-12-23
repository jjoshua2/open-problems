// Copied unchanged from research/lattice-energy-factor/pair.cpp, commit ff44e11 (branch claude/project-thread-2b4jyv).
// Projected pair states (spin 1/2, one spin per site) and the same state multiplied by a factor of its own local energy.
//   host:   psi(x) = det f(up site a, down site b),  H = sum_b J_b S_i.S_j.  A projected Fermi sea is the case f = U V^T.
//   factor: F = exp(-t a u) (1 - t (1 - a) u),  u = E_L(x) - m,  a = 1 / (1 + (R/q)^p),  R = sum_b (J_b r_b / 2)^2,  r_b = psi(x_b)/psi(x)
//   R/N has a narrow typical value, so for q near that value or a little above, ordinary configurations sit mostly in the exponential, whose gain per site does not shrink with N.
//   Near a zero of psi, or far from typical configurations, R is large and a -> 0: one Lanczos step, so psi F stays finite and can change sign.
//
// All ratios come from one N x N matrix M in 2 x 2 blocks, rows = down sites, columns = up sites.  With B = D^-1, D_ab = f(up a, down b), for down site q (electron b) and up site p (electron a):
//   M[q,p] = [ X(q,a) = f(q,.) B(.,a)      Z(q,p) = f(q,p) - f(q,.) B f(.,p) ]
//            [ -B(b,a)                     Y(b,p) = B(b,.) f(.,p)            ]       psi(p and q exchanged) / psi = -det M[q,p]
// A second exchange uses the Schur complement of the first block, and accepting one is a block pivot.  Both cost O(1) per entry.
#include <algorithm>
#include <cmath>
#include <cstring>
#include <random>
#include <vector>
using std::vector;
struct Lat { int N, n, nb; const int *bi, *bj; const double *J, *f; };
struct Obs { double E, R; };
struct Par { double t, m, q, p; double weight(const Obs &o) const { double z = o.R / q; return 1 / (1 + (p == 2 ? z * z : std::pow(z, p))); } double F(const Obs &o) const { double u = o.E - m, a = weight(o); return std::exp(-t * a * u) * (1 - t * (1 - a) * u); } };
struct State {
  const Lat &L; int N, n; vector<int> spin, slot, up, dn; vector<double> M, w, z; double lg; int sg;
  State(const Lat &l) : L(l), N(l.N), n(l.n), spin(N), slot(N), up(n), dn(n), M(size_t(N) * N), w(2 * N), z(2 * N) {}
  double *blk(int q) { return &M[size_t(2 * slot[q]) * N]; } const double *blk(int q) const { return &M[size_t(2 * slot[q]) * N]; }
  void set(const int *x) {
    int a = 0, b = 0; for (int i = 0; i < N; i++) { spin[i] = x[i]; if (x[i] > 0) { up[a] = i; slot[i] = a++; } else { dn[b] = i; slot[i] = b++; } }
    vector<double> D(size_t(n) * n), I(size_t(n) * n, 0.); for (int s = 0; s < n; s++) { for (int k = 0; k < n; k++) D[s * n + k] = L.f[size_t(up[s]) * N + dn[k]]; I[s * n + s] = 1; }
    lg = 0; sg = 1;
    for (int c = 0; c < n; c++) { int p = c; for (int r = c + 1; r < n; r++) if (std::fabs(D[r * n + c]) > std::fabs(D[p * n + c])) p = r;
      if (p != c) { sg = -sg; std::swap_ranges(&D[p * n], &D[p * n] + n, &D[c * n]); std::swap_ranges(&I[p * n], &I[p * n] + n, &I[c * n]); }
      double d = D[c * n + c]; lg += std::log(std::fabs(d)); if (d < 0) sg = -sg; double e = 1 / d; for (int k = 0; k < n; k++) { D[c * n + k] *= e; I[c * n + k] *= e; }
      for (int r = 0; r < n; r++) if (r != c) { double g = D[r * n + c]; if (g == 0) continue; double *dr = &D[r * n], *dc = &D[c * n], *ir = &I[r * n], *ic = &I[c * n]; for (int k = c; k < n; k++) dr[k] -= g * dc[k]; for (int k = 0; k < n; k++) ir[k] -= g * ic[k]; } }
    // I = B, B[b][a]
    for (int s = 0; s < n; s++) { double *m0 = &M[size_t(2 * s) * N], *m1 = m0 + N; vector<double> X(n, 0.); const double *fq = &L.f[size_t(dn[s]) * N];
      for (int k = 0; k < n; k++) { double g = fq[dn[k]]; const double *b = &I[size_t(k) * n]; for (int c = 0; c < n; c++) X[c] += g * b[c]; }
      const double *bs = &I[size_t(s) * n]; for (int c = 0; c < n; c++) { double y = 0, v = fq[up[c]]; for (int k = 0; k < n; k++) { double g = L.f[size_t(up[k]) * N + up[c]]; y += bs[k] * g; v -= X[k] * g; } m0[2 * c] = X[c]; m0[2 * c + 1] = v; m1[2 * c] = -bs[c]; m1[2 * c + 1] = y; } }
  }
  double ratio(int p, int q) const { const double *m = blk(q) + 2 * slot[p]; return -(m[0] * m[N + 1] - m[1] * m[N]); }
  Obs el() const { Obs o{0, 0}; for (int b = 0; b < L.nb; b++) { int i = L.bi[b], j = L.bj[b]; double J = L.J[b]; if (spin[i] == spin[j]) { o.E += J / 4; continue; } if (spin[i] < 0) std::swap(i, j); double r = .5 * J * ratio(i, j); o.E += r - J / 4; o.R += r * r; } return o; }
  // E_L and R after exchanging up site i and down site j (nothing is changed)
  Obs elx(int i, int j) const {
    const double *mj = blk(j); int ci = 2 * slot[i]; double q0 = mj[ci], q1 = mj[ci + 1], q2 = mj[N + ci], q3 = mj[N + ci + 1], d = 1 / (q0 * q3 - q1 * q2), i0 = q3 * d, i1 = -q1 * d, i2 = -q2 * d, i3 = q0 * d; Obs o{0, 0};
    for (int b = 0; b < L.nb; b++) { int p = L.bi[b], q = L.bj[b]; double J = L.J[b]; int sp = p == i ? -1 : p == j ? 1 : spin[p], sq = q == i ? -1 : q == j ? 1 : spin[q];
      if (sp == sq) { o.E += J / 4; continue; } if (sp < 0) std::swap(p, q); double e;   // new up site p, new down site q
      if (p == j && q == i) e = d;                                                       // back again: 1/ratio
      else if (q == i) { const double *g = mj + 2 * slot[p]; e = -(g[0] * g[N + 1] - g[1] * g[N]) * d; }   // rows dual to block i: +- Q^-1 M(j, p)
      else if (p == j) { const double *h = blk(q) + ci; e = -(h[0] * h[N + 1] - h[1] * h[N]) * d; }
      else { const double *h = blk(q), *g = mj + 2 * slot[p]; int cp = 2 * slot[p]; double a0 = h[ci] * i0 + h[ci + 1] * i2, a1 = h[ci] * i1 + h[ci + 1] * i3, b0 = h[N + ci] * i0 + h[N + ci + 1] * i2, b1 = h[N + ci] * i1 + h[N + ci + 1] * i3;
        double e0 = h[cp] - a0 * g[0] - a1 * g[N], e1 = h[cp + 1] - a0 * g[1] - a1 * g[N + 1], e2 = h[N + cp] - b0 * g[0] - b1 * g[N], e3 = h[N + cp + 1] - b0 * g[1] - b1 * g[N + 1]; e = e0 * e3 - e1 * e2; }
      double r = -.5 * J * e; o.E += r - J / 4; o.R += r * r; }
    return o;
  }
  void swap(int i, int j) {
    double *mj = blk(j); int ci = 2 * slot[i], sj = slot[j], si = slot[i]; double q0 = mj[ci], q1 = mj[ci + 1], q2 = mj[N + ci], q3 = mj[N + ci + 1], d = 1 / (q0 * q3 - q1 * q2), i0 = q3 * d, i1 = -q1 * d, i2 = -q2 * d, i3 = q0 * d; double de = q0 * q3 - q1 * q2; lg += std::log(std::fabs(de)); if (-de < 0) sg = -sg;
    double *u = w.data(), *v = z.data(); for (int k = 0; k < N; k++) { u[k] = i0 * mj[k] + i1 * mj[N + k]; v[k] = i2 * mj[k] + i3 * mj[N + k]; }   // Q^-1 M(j, .)
    for (int s = 0; s < n; s++) if (s != sj) for (int k = 0; k < 2; k++) { double *m = &M[size_t(2 * s + k) * N], a = m[ci], b = m[ci + 1]; for (int c = 0; c < N; c++) m[c] -= a * u[c] + b * v[c]; m[ci] = a * i0 + b * i2; m[ci + 1] = -(a * i1 + b * i3); }
    for (int c = 0; c < N; c++) { mj[c] = -u[c]; mj[N + c] = v[c]; } mj[ci] = i0; mj[ci + 1] = -i1; mj[N + ci] = -i2; mj[N + ci + 1] = i3;
    up[si] = j; dn[sj] = i; slot[j] = si; slot[i] = sj; spin[i] = -1; spin[j] = 1;
  }
};
struct Rng { std::mt19937_64 r; std::uniform_real_distribution<> u; Rng(long s) : r(s) {} double operator()() { return u(r); } };
// one sweep = N proposals: exchange on a random bond (80%) or of a random pair, accepted first with |psi|^2 and then with F^2
static long sweep(State &S, const Par &P, bool dress, double &F, Rng &r) {
  const Lat &L = S.L; int N = L.N; long na = 0;
  for (int k = 0; k < N; k++) { int i, j; if (r() < .2) { i = int(r() * N); j = int(r() * N); } else { int b = int(r() * L.nb); i = L.bi[b]; j = L.bj[b]; } if (S.spin[i] == S.spin[j]) continue; if (S.spin[i] < 0) std::swap(i, j);
    double w = S.ratio(i, j), F2 = 1; if (w * w < r()) continue; if (dress) { F2 = P.F(S.elx(i, j)); double z = F2 / F; if (!(z * z >= r())) continue; }
    S.swap(i, j); F = F2; na++; }
  return na;
}
extern "C" {
// tw = t, m, q, p.  mode 0: sample the host; 1: sample psi F.  full: also the local energy of psi F.  out per sample: E_L, R, F, local energy of psi F
void run(int N, int nb, const int *bi, const int *bj, const double *J, const double *f, const double *tw, int mode, int chains, long seed, int burn, int count, int thin, int full, int *x, double *out, int *xs, double *acc) {
  Lat L{N, N / 2, nb, bi, bj, J, f}; Par P{tw[0], tw[1], tw[2], tw[3]}; bool dress = mode && tw[0] != 0;
#pragma omp parallel for schedule(dynamic, 1)
  for (int c = 0; c < chains; c++) {
    Rng r(seed * 1000003L + c); State S(L); S.set(x + size_t(c) * N); double F = P.F(S.el()); long na = 0;
    for (int sw = -burn; sw < count * thin; sw++) {
      if ((sw & 7) == 0) { vector<int> y(S.spin); S.set(y.data()); F = P.F(S.el()); }
      na += sweep(S, P, dress, F, r);
      if (sw >= 0 && sw % thin == thin - 1) { size_t s = size_t(c) * count + sw / thin; double *o = out + s * 4; Obs e = S.el(); double F1 = P.F(e); o[0] = e.E; o[1] = e.R; o[2] = F1; o[3] = 0; if (dress) F = F1; std::copy(S.spin.begin(), S.spin.end(), xs + s * N);
        if (full) for (int b = 0; b < nb; b++) { int i = bi[b], j = bj[b]; if (S.spin[i] == S.spin[j]) { o[3] += J[b] / 4; continue; } if (S.spin[i] < 0) std::swap(i, j); o[3] += .5 * J[b] * S.ratio(i, j) * P.F(S.elx(i, j)) / F1 - J[b] / 4; } }
    }
    std::copy(S.spin.begin(), S.spin.end(), x + size_t(c) * N); acc[c] = double(na) / (double(N) * (burn + count * thin));
  }
}
// from scratch, for tests: log|psi|, sign, E_L, F; per bond psi(x_b)/psi(x), E_L(x_b), F(x_b); err: largest difference between M after an exchange and M rebuilt
void probe(int N, int nb, const int *bi, const int *bj, const double *J, const double *f, const double *tw, int ns, const int *x, double *o, double *rb, double *err) {
  Lat L{N, N / 2, nb, bi, bj, J, f}; Par P{tw[0], tw[1], tw[2], tw[3]};
#pragma omp parallel for
  for (int s = 0; s < ns; s++) { State S(L); S.set(x + size_t(s) * N); Obs e = S.el(); o[4 * s] = S.lg; o[4 * s + 1] = S.sg; o[4 * s + 2] = e.E; o[4 * s + 3] = P.F(e); err[s] = 0;
    for (int b = 0; b < nb; b++) { int i = bi[b], j = bj[b]; double *q = rb + (size_t(s) * nb + b) * 3; q[0] = q[1] = q[2] = 0; if (S.spin[i] == S.spin[j]) continue; if (S.spin[i] < 0) std::swap(i, j); Obs g = S.elx(i, j); q[0] = S.ratio(i, j); q[1] = g.E; q[2] = P.F(g);
      if (b % 7 == 0) { State A(S), C(L); A.swap(i, j); Obs h = A.el(); C.set(A.spin.data()); Obs k = C.el(); err[s] = std::max(err[s], std::fabs(h.E - k.E) / std::max(1., std::fabs(k.E))); for (int q1 = 0; q1 < N; q1++) if (C.spin[q1] < 0) for (int p1 = 0; p1 < N; p1++) if (C.spin[p1] > 0) err[s] = std::max(err[s], std::fabs(A.ratio(p1, q1) - C.ratio(p1, q1)) / std::max(1., std::fabs(C.ratio(p1, q1)))); } } }
}
// d log psi / d f_k for f(i,j) = sum over parameter classes: cls[i*N+j] = k (or -1), sgn = sign.  O[s*K + k]
void derivs(int N, const double *f, int K, const int *cls, const double *sgn, int ns, const int *x, double *O) {
  Lat L{N, N / 2, 0, nullptr, nullptr, nullptr, f};
#pragma omp parallel for
  for (int s = 0; s < ns; s++) { State S(L); S.set(x + size_t(s) * N); double *o = O + size_t(s) * K; std::fill(o, o + K, 0.); for (int b = 0; b < L.n; b++) for (int a = 0; a < L.n; a++) { size_t k = size_t(S.up[a]) * N + S.dn[b]; if (cls[k] >= 0) o[cls[k]] -= sgn[k] * S.M[size_t(2 * b + 1) * N + 2 * a]; } }
}
// d log Psi / d (f classes, t, log q, m) of the full state Psi = psi F, through F as well:  dE_L = sum_b h_b (O(x_b) - O(x)),  dR = 2 sum_b h_b^2 (O(x_b) - O(x)),  h_b = J_b r_b / 2.  O[s*(K+3) + k]
void derivs_full(int N, int nb, const int *bi, const int *bj, const double *J, const double *f, const double *tw, int K, const int *cls, const double *sgn, int ns, const int *x, double *O) {
  Lat L{N, N / 2, nb, bi, bj, J, f}; Par P{tw[0], tw[1], tw[2], tw[3]}; const int n = L.n;
#pragma omp parallel for schedule(dynamic, 8)
  for (int s = 0; s < ns; s++) { State S(L); S.set(x + size_t(s) * N); double *o = O + size_t(s) * (K + 3); std::fill(o, o + K + 3, 0.); Obs e = S.el(); double u = e.E - P.m, a = P.weight(e), g = 1 - P.t * (1 - a) * u, lu = -P.t * a - P.t * (1 - a) / g, la = -P.t * u + P.t * u / g, dq = 2 * std::pow(e.R / P.q, P.p) * (P.p / 2) * a * a, lR = -la * dq / e.R, sum = 0;
    o[K] = -a * u - (1 - a) * u / g; o[K + 1] = la * dq; o[K + 2] = -lu;
    auto add = [&](int up, int dn, double v) { size_t k = size_t(up) * N + dn; if (cls[k] >= 0) o[cls[k]] += sgn[k] * v; }; vector<double> U(n), V(n);
    for (int b = 0; b < nb; b++) { int i = bi[b], j = bj[b]; if (S.spin[i] == S.spin[j]) continue; if (S.spin[i] < 0) std::swap(i, j); double h = .5 * J[b] * S.ratio(i, j), w = lu * h + 2 * lR * h * h; sum += w; int si = S.slot[i], sj = S.slot[j], ci = 2 * si; const double *mj = S.blk(j);
      double q0 = mj[ci], q1 = mj[ci + 1], q2 = mj[N + ci], q3 = mj[N + ci + 1], d = 1 / (q0 * q3 - q1 * q2), i0 = q3 * d, i1 = -q1 * d, i2 = -q2 * d, i3 = q0 * d; for (int c = 0; c < n; c++) { U[c] = i0 * mj[2 * c] + i1 * mj[N + 2 * c]; V[c] = i2 * mj[2 * c] + i3 * mj[N + 2 * c]; }
      for (int r = 0; r < n; r++) { int dr = r == sj ? i : S.dn[r]; const double *m = &S.M[size_t(2 * r + 1) * N]; double A = m[ci], C = m[ci + 1]; for (int c = 0; c < n; c++) { double v = r == sj ? (c == si ? -i2 : V[c]) : c == si ? A * i0 + C * i2 : m[2 * c] - A * U[c] - C * V[c]; add(c == si ? j : S.up[c], dr, -w * v); } } }
    for (int r = 0; r < n; r++) for (int c = 0; c < n; c++) add(S.up[c], S.dn[r], -(1 - sum) * S.M[size_t(2 * r + 1) * N + 2 * c]); }
}
}
