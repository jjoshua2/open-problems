#include <cstdlib>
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
  void assign(const State &o) { spin = o.spin; slot = o.slot; up = o.up; dn = o.dn; lg = o.lg; sg = o.sg; std::memcpy(M.data(), o.M.data(), M.size() * sizeof(double)); }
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
    vector<double> G(size_t(n) * n), X(n), V(n), Y(n); for (int k = 0; k < n; k++) for (int c = 0; c < n; c++) G[k * n + c] = L.f[size_t(up[k]) * N + up[c]];
    for (int s = 0; s < n; s++) { double *m0 = &M[size_t(2 * s) * N], *m1 = m0 + N; const double *fq = &L.f[size_t(dn[s]) * N], *bs = &I[size_t(s) * n]; for (int c = 0; c < n; c++) { X[c] = 0; V[c] = fq[up[c]]; Y[c] = 0; }
      for (int k = 0; k < n; k++) { double g = fq[dn[k]]; const double *b = &I[size_t(k) * n]; for (int c = 0; c < n; c++) X[c] += g * b[c]; }
      for (int k = 0; k < n; k++) { double g = X[k], h = bs[k]; const double *b = &G[size_t(k) * n]; for (int c = 0; c < n; c++) { V[c] -= g * b[c]; Y[c] += h * b[c]; } }
      for (int c = 0; c < n; c++) { m0[2 * c] = X[c]; m0[2 * c + 1] = V[c]; m1[2 * c] = -bs[c]; m1[2 * c + 1] = Y[c]; } }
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
// Second order.  W = sum_b h_b [E_L(x_b) - E_L(x)],  h_b = J_b r_b / 2: how E_L changes along the moves of H.  It is the second term of imaginary time,
//   log psi(tau) = log psi - tau E_L + tau^2/2 W + ...,  W = (H^2 psi)/psi - E_L^2, a sum of connected pairs of bonds, so its size grows like N and distant pairs can be dropped (near lists).
//   factor: F = exp(a (-t u + s v)) (1 + (1 - a) (-t u + s (v + u^2))),  v = W - w,  a = 1 / (1 + (R/q)^2 + (v/k)^2).  (v/k)^2 is needed because W has a long tail that exp() would blow up.  Near a zero of psi, a -> 0 and two Lanczos steps remain: v + u^2 = (H^2 psi)/psi + ... diverges only like 1/psi, but only if W holds all pairs.
//   Closer still, W loses its digits to rounding, so s fades as s / (1 + (R / 100000 q)^2) and one Lanczos step remains there.
struct Near { const int *ptr, *idx; };
// The factor may be made of another operator than H: J are then the couplings of that operator (the kernel), and energy_couplings those of H on the same bonds.
static const double *JH = nullptr;
struct Obs2 { double E, R, W; };
struct Par2 { double t, m, q, s, w, c, k; double G(const Obs2 &o) const { double f = F(o); return c == 0 ? f : std::sqrt(f * f + c * c); } double F(const Obs2 &o) const { double z = o.R / q, y = s / (1 + 1e-10 * z * z), u = o.E - m, v = o.W - w, a = 1 / (1 + z * z + v * v / (k * k)); double poly = (1 - a) * (std::getenv("POLY") ? std::atof(std::getenv("POLY")) : 1.0) * (-t * u + y * (v + u * u)); const char *tc = std::getenv("TANHCAP"); if (tc) { double cap = std::atof(tc); if (cap > 0) poly = cap * std::tanh(poly / cap); } return std::exp(std::min(300., a * (-t * u + y * v))) * (1 + poly); } };
// All pairs of bonds at once.  For bonds b (up i, down j) and l (up p, down q) that share no site, psi(both exchanged) / psi(b exchanged) = -det(B - A Q^-1 G) with the 2 x 2 blocks B = M[q,p], A = M[q,i], G = M[j,p], Q = M[j,i], and
//   det(B - A Q^-1 G) = det B - sum cof(B) . (A Q^-1 G) + det A det G / det Q.
// The sum over l of the second term is Q^-1 . Z[j,i] with Z = M C M, C sparse (the cofactors of the bonds' blocks), and of the third (P S P)[j,i] / det Q with P the minors.  Summed over b as well, both become traces, so all pairs cost O(nb N + N^2) instead of O(nb^2).
// Bonds that share a site with b give 0 in these sums and are added one by one (nr must hold exactly those).
struct Work { vector<double> Y, P, Y2; };
static Obs2 obs2_all(const State &S, const Near &nr, vector<double> &h, Work &w) {
  const Lat &L = S.L; const int N = L.N, n = L.n, nb = L.nb; const double *M = S.M.data(); Obs2 o{0, 0, 0}; size_t NN = size_t(N) * N, nn = size_t(n) * n; w.Y.assign(NN, 0.); w.P.resize(nn); w.Y2.assign(nn, 0.);
  for (int r = 0; r < n; r++) { const double *a = M + size_t(2 * r) * N, *b = a + N; double *p = &w.P[size_t(r) * n]; for (int c = 0; c < n; c++) p[c] = a[2 * c] * b[2 * c + 1] - a[2 * c + 1] * b[2 * c]; }
  for (int b = 0; b < nb; b++) { int i = L.bi[b], j = L.bj[b]; double J = L.J[b]; if (S.spin[i] == S.spin[j]) { h[b] = 0; o.E += J / 4; continue; } if (S.spin[i] < 0) std::swap(i, j); int p = S.slot[i], q = S.slot[j]; double g = -.5 * J, r = g * w.P[size_t(q) * n + p]; h[b] = r; o.E += r - J / 4; o.R += r * r;
    const double *a0 = M + size_t(2 * q) * N, *a1 = a0 + N; double c00 = g * a1[2 * p + 1], c11 = g * a0[2 * p], c01 = -g * a1[2 * p], c10 = -g * a0[2 * p + 1], *y0 = &w.Y[size_t(2 * p) * N], *y1 = y0 + N;
    for (int c = 0; c < N; c++) { y0[c] += c00 * a0[c] + c10 * a1[c]; y1[c] += c01 * a0[c] + c11 * a1[c]; } const double *P = &w.P[size_t(q) * n]; double *y = &w.Y2[size_t(p) * n]; for (int c = 0; c < n; c++) y[c] += g * P[c]; }
  // both long sums over pairs of bonds are traces:  - tr(Y Y) + tr(Y2 Y2),  Y = C M,  Y2 = g P
  auto trace = [](const double *a, int m) { double z = 0; for (int r0 = 0; r0 < m; r0 += 32) for (int c0 = r0; c0 < m; c0 += 32) { double y = 0; for (int r = r0; r < std::min(m, r0 + 32); r++) { const double *x = a + size_t(r) * m, *v = a + r; for (int c = c0; c < std::min(m, c0 + 32); c++) y += x[c] * v[size_t(c) * m]; } z += c0 == r0 ? y : 2 * y; } return z; };
  o.W = trace(w.Y2.data(), n) - trace(w.Y.data(), N);
  // the bonds that share a site with b (their terms in the traces vanish), and the diagonal
  for (int b = 0; b < nb; b++) { int i = L.bi[b], j = L.bj[b]; if (S.spin[i] == S.spin[j]) continue; if (S.spin[i] < 0) std::swap(i, j); int si = S.slot[i]; const double *P = &w.P[size_t(S.slot[j]) * n]; double D = 0, diag = 0;
    for (int k = nr.ptr[b]; k < nr.ptr[b + 1]; k++) { int c = nr.idx[k], p = L.bi[c], q = L.bj[c]; double J = L.J[c]; int sp = p == i ? -1 : p == j ? 1 : S.spin[p], sq = q == i ? -1 : q == j ? 1 : S.spin[q]; diag += (sp == sq ? J / 4 : -J / 4) - (S.spin[p] == S.spin[q] ? J / 4 : -J / 4);
      if (sp == sq) continue; if (sp < 0) std::swap(p, q); double e; if (p == j && q == i) e = 1; else if (q == i) e = -P[S.slot[p]]; else if (p == j) e = -w.P[size_t(S.slot[q]) * n + si]; else continue; D -= .5 * J * e; }
    o.W += -.5 * L.J[b] * (D + P[si] * diag); }
  return o;
}
// The same for a kernel that couples every pair of sites (K, N x N, zero diagonal): plain matrix products, O(N^3).
static const double *KD = nullptr;
static Obs2 obs2_dense(const State &S, const double *K, Work &w) {
  const int N = S.N, n = S.n; const double *M = S.M.data(); Obs2 o{0, 0, 0}; const size_t NN = size_t(N) * N, nn = size_t(n) * n; w.Y.assign(NN, 0.); w.P.resize(nn); w.Y2.assign(nn, 0.); static thread_local vector<double> C, g, kd, ku, F, A; C.resize(NN); g.resize(nn); kd.resize(nn); ku.resize(nn); F.assign(N, 0.); A.assign(nn, 0.);
  for (int i = 0; i < N; i++) { double y = 0; const double *k = K + size_t(i) * N; for (int j = 0; j < N; j++) y += k[j] * S.spin[j]; F[i] = y; o.E += .125 * S.spin[i] * y; }
  for (int q = 0; q < n; q++) { const double *k = K + size_t(S.dn[q]) * N, *u = K + size_t(S.up[q]) * N; for (int p = 0; p < n; p++) { g[size_t(q) * n + p] = -.5 * k[S.up[p]]; kd[size_t(q) * n + p] = k[S.dn[p]]; ku[size_t(q) * n + p] = u[S.up[p]]; } }
  for (int q = 0; q < n; q++) { const double *a = M + size_t(2 * q) * N, *b = a + N; for (int p = 0; p < n; p++) { double G = g[size_t(q) * n + p], P = a[2 * p] * b[2 * p + 1] - a[2 * p + 1] * b[2 * p], h = G * P; w.P[size_t(q) * n + p] = P; o.E += h; o.R += h * h;
      double *c0 = &C[size_t(2 * p) * N + 2 * q], *c1 = c0 + N; c0[0] = G * b[2 * p + 1]; c0[1] = -G * a[2 * p + 1]; c1[0] = -G * b[2 * p]; c1[1] = G * a[2 * p]; } }
  auto mul = [](const double *a, const double *b, double *c, int m) { for (int i = 0; i < m; i++) { double *z = c + size_t(i) * m; int k = 0; for (; k + 3 < m; k += 4) { const double *y = b + size_t(k) * m, *v = y + m, *r = v + m, *s = r + m; double p = a[size_t(i) * m + k], q = a[size_t(i) * m + k + 1], t = a[size_t(i) * m + k + 2], u = a[size_t(i) * m + k + 3]; for (int j = 0; j < m; j++) z[j] += p * y[j] + q * v[j] + t * r[j] + u * s[j]; } for (; k < m; k++) { const double *y = b + size_t(k) * m; double p = a[size_t(i) * m + k]; for (int j = 0; j < m; j++) z[j] += p * y[j]; } } };
  auto trace = [](const double *a, int m) { double z = 0; for (int r = 0; r < m; r++) for (int c = 0; c < m; c++) z += a[size_t(r) * m + c] * a[size_t(c) * m + r]; return z; };
  mul(C.data(), M, w.Y.data(), N); vector<double> &gt = C; for (int q = 0; q < n; q++) for (int p = 0; p < n; p++) gt[size_t(p) * n + q] = g[size_t(q) * n + p]; mul(gt.data(), w.P.data(), w.Y2.data(), n); o.W = trace(w.Y2.data(), n) - trace(w.Y.data(), N); mul(kd.data(), w.P.data(), A.data(), n); mul(w.P.data(), ku.data(), A.data(), n);
  for (int q = 0; q < n; q++) for (int p = 0; p < n; p++) { size_t k = size_t(q) * n + p; double G = g[k], kk = -2 * G; o.W += G * (w.P[k] * -.5 * (F[S.up[p]] - F[S.dn[q]] + 2 * kk) + .5 * A[k] - .5 * kk); }
  return o;
}
static Obs2 obs2(const State &S, const Near &nr, vector<double> &h) {
  if (KD) { static thread_local Work w; return obs2_dense(S, KD, w); }
  if (nr.ptr[S.L.nb] < 0) { static thread_local Work w; Near n2{nr.ptr + S.L.nb + 1, nr.idx}; return obs2_all(S, n2, h, w); }
  const Lat &L = S.L; const int N = L.N, nb = L.nb; const double *M = S.M.data(); Obs2 o{0, 0, 0};
  for (int b = 0; b < nb; b++) { int i = L.bi[b], j = L.bj[b]; double J = L.J[b]; if (S.spin[i] == S.spin[j]) { h[b] = 0; o.E += J / 4; continue; } if (S.spin[i] < 0) std::swap(i, j); double r = .5 * J * S.ratio(i, j); h[b] = r; o.E += r - J / 4; o.R += r * r; }
  for (int b = 0; b < nb; b++) { if (h[b] == 0) continue; int i = L.bi[b], j = L.bj[b]; if (S.spin[i] < 0) std::swap(i, j);
    const double *mj = S.blk(j); int ci = 2 * S.slot[i]; double q0 = mj[ci], q1 = mj[ci + 1], q2 = mj[N + ci], q3 = mj[N + ci + 1], d = 1 / (q0 * q3 - q1 * q2), i0 = q3 * d, i1 = -q1 * d, i2 = -q2 * d, i3 = q0 * d, D = 0;
    for (int k = nr.ptr[b]; k < nr.ptr[b + 1]; k++) { int c = nr.idx[k], p = L.bi[c], q = L.bj[c]; double J = L.J[c]; int sp = p == i ? -1 : p == j ? 1 : S.spin[p], sq = q == i ? -1 : q == j ? 1 : S.spin[q]; double was = S.spin[p] == S.spin[q] ? J / 4 : h[c] - J / 4;
      if (sp == sq) { D += J / 4 - was; continue; } if (sp < 0) std::swap(p, q); double e; const double *g = mj + 2 * S.slot[p];
      if (p == j && q == i) e = d; else if (q == i) e = -(g[0] * g[N + 1] - g[1] * g[N]) * d;
      else { const double *H = M + size_t(2 * S.slot[q]) * N; if (p == j) { H += ci; e = -(H[0] * H[N + 1] - H[1] * H[N]) * d; }
        else { int cp = 2 * S.slot[p]; double a0 = H[ci] * i0 + H[ci + 1] * i2, a1 = H[ci] * i1 + H[ci + 1] * i3, b0 = H[N + ci] * i0 + H[N + ci + 1] * i2, b1 = H[N + ci] * i1 + H[N + ci + 1] * i3;
          double e0 = H[cp] - a0 * g[0] - a1 * g[N], e1 = H[cp + 1] - a0 * g[1] - a1 * g[N + 1], e2 = H[N + cp] - b0 * g[0] - b1 * g[N], e3 = H[N + cp + 1] - b0 * g[1] - b1 * g[N + 1]; e = e0 * e3 - e1 * e2; } }
      D += -.5 * J * e - J / 4 - was; }
    o.W += h[b] * D; }
  return o;
}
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
void energy_couplings(const double *j) { JH = j; }
void dense_kernel(const double *k) { KD = k; }     // null: the kernel is the bond list again
// second-order state.  tw = t, m, q, s, w, t1, c, k.  c > 0 samples sqrt(F^2 + c^2) in place of F: a guide without zeros, for tuning (then use every = 0).
// Sampling in three stages: |psi|^2, then the first-order factor with t1 = tw[5], then the rest.  every: local energy of Psi for one sample in `every` (NaN otherwise).
// out per sample: E_L, R, W, F, local energy of Psi
void run2(int N, int nb, const int *bi, const int *bj, const double *J, const double *f, const int *ptr, const int *idx, const double *tw, int chains, long seed, int burn, int count, int thin, int every, int *x, double *out, int *xs, double *acc) {
  Lat L{N, N / 2, nb, bi, bj, J, f}; Near nr{ptr, idx}; Par2 P{tw[0], tw[1], tw[2], tw[3], tw[4], tw[6], tw[7]}; Par P1{tw[5], tw[1], tw[2], 2.}; const double *Je = JH ? JH : J; const int T = count * thin; bool dress = tw[0] != 0 || tw[3] != 0;
#pragma omp parallel for schedule(dynamic, 1)
  for (int c = 0; c < chains; c++) {
    Rng r(seed * 1000003L + c); State S(L), A(L); vector<double> h(nb); S.set(x + size_t(c) * N); A.assign(S); long na = 0; Obs2 o = obs2(S, nr, h); double F = P.G(o), G = P1.F({o.E, o.R});
    for (int sw = -burn; sw < T; sw++) {
      if ((sw & 7) == 0) { vector<int> y(S.spin); S.set(y.data()); o = obs2(S, nr, h); F = P.G(o); G = P1.F({o.E, o.R}); }
      for (int k = 0; k < N; k++) { int i, j; if (r() < .2) { i = int(r() * N); j = int(r() * N); } else { int b = int(r() * nb); i = bi[b]; j = bj[b]; } if (S.spin[i] == S.spin[j]) continue; if (S.spin[i] < 0) std::swap(i, j);
        double w = S.ratio(i, j); if (w * w < r()) continue; if (!dress) { S.swap(i, j); na++; continue; }
        double g = P1.F(S.elx(i, j)), z = g / G; if (!(z * z >= r())) continue; A.assign(S); A.swap(i, j); Obs2 p = obs2(A, nr, h); double F2 = P.G(p), y = F2 / F / z; if (!(y * y >= r())) continue; S.assign(A); F = F2; G = g; o = p; na++; }
      if (sw >= 0 && sw % thin == thin - 1) { size_t s = size_t(c) * count + sw / thin; double *q = out + 5 * s; if (!dress) { o = obs2(S, nr, h); F = P.G(o); } q[0] = o.E; q[1] = o.R; q[2] = o.W; q[3] = F; q[4] = NAN; std::copy(S.spin.begin(), S.spin.end(), xs + s * N);
        if (every && (sw / thin) % every == 0) { q[4] = 0; for (int b = 0; b < nb; b++) { int i = bi[b], j = bj[b]; if (S.spin[i] == S.spin[j]) { q[4] += Je[b] / 4; continue; } if (S.spin[i] < 0) std::swap(i, j); A.assign(S); A.swap(i, j); if (Je[b] == 0) continue; q[4] += .5 * Je[b] * S.ratio(i, j) * P.G(obs2(A, nr, h)) / F - Je[b] / 4; } } }
    }
    std::copy(S.spin.begin(), S.spin.end(), x + size_t(c) * N); acc[c] = double(na) / (double(N) * (burn + T));
  }
}
// E_L, R, W of each configuration and of all its neighbours, with h_b: everything needed to change t, q, s, w afterwards.  o: ns x (nb + 1) x 4 = E, R, W, h_b (last row: the configuration itself; parallel bonds hold h = 0)
void table2(int N, int nb, const int *bi, const int *bj, const double *J, const double *f, const int *ptr, const int *idx, int ns, const int *x, double *o) {
  Lat L{N, N / 2, nb, bi, bj, J, f}; Near nr{ptr, idx};
#pragma omp parallel for schedule(dynamic, 1)
  for (int s = 0; s < ns; s++) { State S(L), A(L); vector<double> h(nb), h0(nb); S.set(x + size_t(s) * N); double *q = o + size_t(s) * (nb + 1) * 4; Obs2 e = obs2(S, nr, h0); q[4 * nb] = e.E; q[4 * nb + 1] = e.R; q[4 * nb + 2] = e.W; q[4 * nb + 3] = 0;
    for (int b = 0; b < nb; b++, q += 4) { q[0] = q[1] = q[2] = q[3] = 0; int i = bi[b], j = bj[b]; if (S.spin[i] == S.spin[j]) continue; if (JH && JH[b] == 0) continue; if (S.spin[i] < 0) std::swap(i, j); A.assign(S); A.swap(i, j); e = obs2(A, nr, h); q[0] = e.E; q[1] = e.R; q[2] = e.W; q[3] = .5 * (JH ? JH[b] : J[b]) * S.ratio(i, j); } }
}
}
