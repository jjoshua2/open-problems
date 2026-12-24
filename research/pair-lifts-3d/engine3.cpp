// 3D electron gas in a cube (Gamma, balanced closed shells): the state of jstate3.py with closed-form derivatives, its sampler and its
// local-energy factor.  Copy of ../dress-3d/engine3.cpp with one more term, the pair lifts (function lifted).  Positions in units of rs, energies in microhartree per electron.  SPDX-License-Identifier: Apache-2.0
#include <algorithm>
#include <cmath>
#include <complex>
#include <cstring>
#include <random>
#include <vector>
#ifndef NE
#define NE 14
#endif
constexpr int N = NE, U = N / 2, H = 3 * N, NW = 7, NF = 4, PAIRS = N * (N - 1) / 2, NL = 96;
static const double PW[NW] = {.34, .48, .68, .95, 1.35, 1.9, 2.7}; static const int FI[NF] = {1, 2, 3, 4};   // field widths are pair widths 1 to 4
static inline double sq(double x) { return x * x; }
struct Par { double u[NW][2], h[NW][2], p[4], ps[4], fg[NF][2], fv[NF][3], ft[NF][3], fs[8], f0, orb[3], flow[2], lift[NL]; };   // order of the flat parameter array
struct Cell {   // geometry handed over from Python
  double rs, L, k, K, v0; int nsh, norb, nvw; const int *sh, *shi; const double *orb; const int *oi; const int *vw; const double *vc; int nem, nli, ncl; const int *oc, *em, *li;   // oc, em: occupied and empty waves; li: (from up, to up, from down, to down, class); oi: -1 occupied, else shell of extra pairing
};
struct Out { double val, sign, lap, V, g2, E; };
struct Jet { double v, g[3], l; };
static inline Jet mul(const Jet &a, const Jet &b) { Jet c; c.v = a.v * b.v; double d = 0; for (int i = 0; i < 3; i++) { c.g[i] = a.g[i] * b.v + a.v * b.g[i]; d += a.g[i] * b.g[i]; } c.l = a.l * b.v + a.v * b.l + 2 * d; return c; }
static inline Jet lin(double s, const Jet &a, double t, const Jet &b) { Jet c; c.v = s * a.v + t * b.v; for (int i = 0; i < 3; i++) c.g[i] = s * a.g[i] + t * b.g[i]; c.l = s * a.l + t * b.l; return c; }

struct Work {
  double hv[PAIRS][NF][8], hg[PAIRS][NF][3][8], hl[PAIRS][NF][8], Z[N][2][NF][8], DS[N][2][NF][3][8], W[N][2][NF][8];
  double J[H][H], JJ[H][H], Hy[H][H], y[H], ly[H], Gy[H], ga[H];
  std::vector<double> cu, su, cd, sd, cls; std::vector<std::complex<double>> z; double M[U][U], B[U][U], Mg[3][U][U], Mh[6][U][U], MB[3][U][U], BM[3][U][U], MBM[3][3][U][U];
};
static void rho(const Cell &c, const double *x, const int *w, int nw, double *C, double *S, int from, int to) {   // sums of cos and sin over electrons from..to
  std::fill(C, C + nw, 0.); std::fill(S, S + nw, 0.); constexpr int Q = 8; double e[3][2 * Q + 1], f[3][2 * Q + 1];
  for (int i = from; i < to; i++) {
    for (int a = 0; a < 3; a++) { double t = c.k * x[3 * i + a], cs = std::cos(t), sn = std::sin(t); e[a][Q] = 1; f[a][Q] = 0; for (int n = 1; n <= Q; n++) { e[a][Q + n] = e[a][Q + n - 1] * cs - f[a][Q + n - 1] * sn; f[a][Q + n] = f[a][Q + n - 1] * cs + e[a][Q + n - 1] * sn; e[a][Q - n] = e[a][Q + n]; f[a][Q - n] = -f[a][Q + n]; } }
    for (int q = 0; q < nw; q++) { int A = Q + w[3 * q], B = Q + w[3 * q + 1], D = Q + w[3 * q + 2]; double r = e[0][A] * e[1][B] - f[0][A] * f[1][B], s = e[0][A] * f[1][B] + f[0][A] * e[1][B]; C[q] += r * e[2][D] - s * f[2][D]; S[q] += r * f[2][D] + s * e[2][D]; }
  }
}
static bool inverse(double (&A)[U][U], double (&B)[U][U], double &ld, double &sg) {
  double M[U][U]; std::memcpy(M, A, sizeof M); std::memset(B, 0, sizeof B); for (int i = 0; i < U; i++) B[i][i] = 1; ld = 0; sg = 1;
  for (int i = 0; i < U; i++) {
    int q = i; for (int j = i + 1; j < U; j++) if (std::fabs(M[j][i]) > std::fabs(M[q][i])) q = j;
    if (q != i) { sg = -sg; for (int j = 0; j < U; j++) { std::swap(M[i][j], M[q][j]); std::swap(B[i][j], B[q][j]); } }
    double p = M[i][i]; ld += std::log(std::fabs(p)); if (p < 0) sg = -sg; p = 1 / p; for (int j = 0; j < U; j++) { M[i][j] *= p; B[i][j] *= p; }
    for (int t = 0; t < U; t++) if (t != i) { double z = M[t][i]; for (int j = 0; j < U; j++) { M[t][j] -= z * M[i][j]; B[t][j] -= z * B[i][j]; } }
  }
  return true;
}
// The pair lifts: determinants -> determinants (1 + S),  S = sum over lifts c_class (wave a of the up determinant replaced by A) (wave b of the down one by B),  A + B = a + b.
// With F the waves at the moved positions, V = F_occupied^-1 and R = V F_empty, S = sum c R_up[a][A] R_down[b][B].  Moving electron i along x changes R by V[.][i] e_ix, where
// e_ix = d_x F_empty(i) - d_x F_occupied(i) R, so every derivative is a product of these small vectors.  Adds log|1 + S| to Gy and Hy, returns 1 + S; w.cls: d log psi / d c.  second = false leaves out Hy.
typedef std::complex<double> cd;
static inline cd mulc(cd a, cd b) { return {a.real() * b.real() - a.imag() * b.imag(), a.real() * b.imag() + a.imag() * b.real()}; }
static double lifted(const Cell &c, const double *C, Work &w, bool second) {
  const int E = c.nem, T = c.nli; const double k = c.k; w.z.assign(2 * (U * U * 2 + U * E * 3 + 3 * U * E + 3 * U * U + 3 * U * U + U * E) + U * E, cd(0)); w.cls.assign(NL, 0.);
  cd *z = w.z.data(); auto take = [&](int n) { cd *q = z; z += n; return q; }; cd *F[2], *V[2], *R[2], *P[2], *G[2], *X[2], *Q[2], *t[2], *vv[2];
  for (int s = 0; s < 2; s++) {
    F[s] = take(U * U); V[s] = take(U * U); G[s] = take(U * E); R[s] = take(U * E); P[s] = take(U * E); X[s] = take(3 * U * E); Q[s] = take(3 * U * U); t[s] = take(3 * U * U); vv[s] = take(U * E);
    for (int i = 0; i < U; i++) {
      const double *y = w.y + 3 * (i + s * U); cd e[3][17]; for (int b = 0; b < 3; b++) { e[b][8] = 1; cd u(std::cos(k * y[b]), std::sin(k * y[b])); for (int n = 1; n <= 8; n++) { e[b][8 + n] = mulc(e[b][7 + n], u); e[b][8 - n] = std::conj(e[b][8 + n]); } }
      auto wave = [&](const int *q) { return mulc(mulc(e[0][8 + q[0]], e[1][8 + q[1]]), e[2][8 + q[2]]); }; for (int a = 0; a < U; a++) F[s][i * U + a] = wave(c.oc + 3 * a); for (int a = 0; a < E; a++) G[s][i * E + a] = wave(c.em + 3 * a);
    }
    std::vector<cd> M(F[s], F[s] + U * U); cd *B = V[s]; for (int i = 0; i < U; i++) B[i * U + i] = 1;   // V[a][i]
    for (int i = 0; i < U; i++) {
      int q = i; for (int j = i + 1; j < U; j++) if (std::norm(M[j * U + i]) > std::norm(M[q * U + i])) q = j;
      if (q != i) for (int j = 0; j < U; j++) { std::swap(M[i * U + j], M[q * U + j]); std::swap(B[i * U + j], B[q * U + j]); }
      cd p = 1. / M[i * U + i]; for (int j = 0; j < U; j++) { M[i * U + j] = mulc(M[i * U + j], p); B[i * U + j] = mulc(B[i * U + j], p); }
      for (int r = 0; r < U; r++) if (r != i) { cd f = M[r * U + i]; for (int j = 0; j < U; j++) { M[r * U + j] -= mulc(f, M[i * U + j]); B[r * U + j] -= mulc(f, B[i * U + j]); } }
    }
    for (int a = 0; a < U; a++) for (int i = 0; i < U; i++) { cd f = V[s][a * U + i]; for (int e = 0; e < E; e++) R[s][a * E + e] += mulc(f, G[s][i * E + e]); }
  }
  double S = 0; for (int l = 0; l < T; l++) { const int *q = c.li + 5 * l; cd a = R[0][q[0] * E + q[1]], b = R[1][q[2] * E + q[3]]; double f = C[q[4]]; w.cls[q[4]] += a.real() * b.real() - a.imag() * b.imag(); P[0][q[0] * E + q[1]] += f * b; P[1][q[2] * E + q[3]] += f * a; }
  for (int q = 0; q < c.ncl; q++) S += C[q] * w.cls[q]; const double D = 1 / (1 + S); double g[H]; cd *W = take(U * E);
  for (int s = 0; s < 2; s++) {
    for (int j = 0; j < U; j++) for (int a = 0; a < U; a++) { cd f = V[s][a * U + j]; for (int e = 0; e < E; e++) vv[s][j * E + e] += mulc(f, P[s][a * E + e]); }
    for (int i = 0; i < U; i++) for (int b = 0; b < 3; b++) {
      cd *x = X[s] + (3 * i + b) * E; for (int e = 0; e < E; e++) x[e] = cd(0, k * c.em[3 * e + b]) * G[s][i * E + e];
      for (int a = 0; a < U; a++) if (int o = c.oc[3 * a + b]) { cd f = cd(0, k * o) * F[s][i * U + a]; for (int e = 0; e < E; e++) x[e] -= mulc(f, R[s][a * E + e]); for (int j = 0; j < U; j++) t[s][(3 * i + b) * U + j] += mulc(f, V[s][a * U + j]); }
      for (int j = 0; j < U; j++) { cd f = 0; for (int e = 0; e < E; e++) f += mulc(vv[s][j * E + e], x[e]); Q[s][(3 * i + b) * U + j] = f; }
      g[3 * (i + s * U) + b] = Q[s][(3 * i + b) * U + i].real() * D;
    }
    if (!second) continue;
    for (int i = 0; i < U; i++) for (int b = 0; b < 3; b++) for (int j = 0; j < U; j++) for (int d = 0; d < 3; d++) w.Hy[3 * (i + s * U) + b][3 * (j + s * U) + d] -= D * (mulc(t[s][(3 * j + d) * U + i], Q[s][(3 * i + b) * U + j]) + mulc(t[s][(3 * i + b) * U + j], Q[s][(3 * j + d) * U + i])).real();
    for (int i = 0; i < U; i++) for (int b = 0; b < 3; b++) for (int d = 0; d <= b; d++) {
      double f = 0; for (int e = 0; e < E; e++) f -= k * k * c.em[3 * e + b] * c.em[3 * e + d] * mulc(vv[s][i * E + e], G[s][i * E + e]).real();
      for (int a = 0; a < U; a++) if (int o = c.oc[3 * a + b] * c.oc[3 * a + d]) { cd u = 0; for (int e = 0; e < E; e++) u += mulc(vv[s][i * E + e], R[s][a * E + e]); f += k * k * o * mulc(u, F[s][i * U + a]).real(); }
      int A = 3 * (i + s * U) + b, B = 3 * (i + s * U) + d; w.Hy[A][B] += D * f; if (b != d) w.Hy[B][A] += D * f; }
  }
  if (second) for (int i = 0; i < U; i++) for (int b = 0; b < 3; b++) {   // one electron of each spin
    std::fill(W, W + U * E, cd(0)); const cd *x = X[0] + (3 * i + b) * E; for (int l = 0; l < T; l++) { const int *q = c.li + 5 * l; double f = C[q[4]]; if (f != 0) W[q[2] * E + q[3]] += f * mulc(V[0][q[0] * U + i], x[q[1]]); }
    for (int j = 0; j < U; j++) { cd u[512]; std::fill(u, u + E, cd(0)); for (int a = 0; a < U; a++) { cd f = V[1][a * U + j]; for (int e = 0; e < E; e++) u[e] += mulc(f, W[a * E + e]); }
      for (int d = 0; d < 3; d++) { const cd *r = X[1] + (3 * j + d) * E; double f = 0; for (int e = 0; e < E; e++) f += u[e].real() * r[e].real() - u[e].imag() * r[e].imag(); w.Hy[3 * i + b][3 * (j + U) + d] += D * f; w.Hy[3 * (j + U) + d][3 * i + b] += D * f; } }
  }
  for (int i = 0; i < H; i++) { w.Gy[i] += g[i]; if (second) for (int j = 0; j < H; j++) w.Hy[i][j] -= g[i] * g[j]; }
  for (double &q : w.cls) q *= D; return 1 + S;
}
// log psi, gradient, Laplacian, local energy; der: d log psi / d parameter.  a0 softens contacts, as in jstate3.local
static Out local(const Cell &c, const Par &P, const double *x, double a0, double *gr, Work &w, bool pot = true, double *der = nullptr) {   // pot = false: no potential and no Laplacian
  Out o{}; const double k = c.k, ik2 = 1 / (k * k), r3 = std::sqrt(3.); double val = 0, lap = 0, a = P.f0, la = 0, V = 0; double *ga = w.ga;
  std::fill(gr, gr + H, 0.); std::fill(ga, ga + H, 0.); std::memset(w.Z, 0, sizeof w.Z); std::memset(w.DS, 0, sizeof w.DS); std::memset(w.J, 0, sizeof w.J); std::memset(w.ly, 0, sizeof w.ly); std::copy(x, x + H, w.y); for (int i = 0; i < H; i++) w.J[i][i] = 1;
  bool field = P.f0 != 0; for (const double *q = &P.fg[0][0]; q < &P.fs[0] + 8; q++) field |= *q != 0; field |= der != nullptr; double shr[8] = {0}, sht[8] = {0}, capf = 0;
  double be[NW]; for (int q = 0; q < NW; q++) be[q] = -1 / sq(PW[q]); int n = 0;
  for (int i = 0; i < N; i++) for (int j = 0; j < i; j++, n++) {
    int s = (i < U) != (j < U); double sn[3], cs[3], s0[3], s1[3], s2[3], tau = 0, tl = 0, ss = 0, tv = 0;
    for (int b = 0; b < 3; b++) {
      double d = k * (x[3 * i + b] - x[3 * j + b]); sn[b] = std::sin(d); cs[b] = std::cos(d); double v = 1 - cs[b], q = 1 + v / 3 + 2 * v * v / 15, q1 = 1. / 3 + 4 * v / 15;
      s0[b] = sn[b] * q / k; s1[b] = cs[b] * q + sq(sn[b]) * q1; s2[b] = k * sn[b] * (-q + 3 * cs[b] * q1 + sq(sn[b]) * 4 / 15); tau += v * (1 + v / 6 + 2 * v * v / 45); tl += s1[b]; ss += sq(s0[b]);
      tv += v * (1 + v * (1. / 6 + v * (2. / 45 + v * (1. / 70 + v * (8. / 1575 + v * 4 / 2079)))));
    }
    tau *= ik2; double g[NW], F0 = 0, F1 = 0, F2 = 0, G0 = 0, G1 = 0, G2 = 0; for (int q = 0; q < NW; q++) g[q] = std::exp(be[q] * tau);
    for (int q = 0; q < NW; q++) { double t = P.u[q][s] * g[q], z = P.h[q][s] * g[q]; F0 += t; F1 += be[q] * t; F2 += sq(be[q]) * t; G0 += z; G1 += be[q] * z; G2 += sq(be[q]) * z; }
    double R = std::sqrt(2 * tau + a0 * a0), e = std::exp(-R * R) * c.rs * (s ? .5 : .25), iR = 1 / R; F0 += R * e; F1 += e * (iR - 2 * R); F2 += e * (-iR * iR * iR - 4 * iR + 4 * R);
    if (a0 > 0) V += iR + a0 * a0 * iR * iR * iR * (s ? .5 : .25); else V += k / std::sqrt(2 * tv);
    val += F0; lap += 2 * (F1 * tl + F2 * ss); for (int b = 0; b < 3; b++) { gr[3 * i + b] += F1 * s0[b]; gr[3 * j + b] -= F1 * s0[b]; }
    // moved positions
    double fl = (s ? -P.flow[0] : P.flow[0]) + P.flow[1];
    for (int b = 0; b < 3; b++) {
      double xi = G0 * s0[b] + fl * k * sn[b], l = 2 * ((G1 * tl + G2 * ss) * s0[b] + G0 * s2[b] + 2 * G1 * s0[b] * s1[b] - fl * k * k * k * sn[b]); w.y[3 * i + b] += xi; w.y[3 * j + b] -= xi; w.ly[3 * i + b] += l; w.ly[3 * j + b] -= l;
      for (int d = 0; d < 3; d++) { double D = G1 * s0[b] * s0[d] + (b == d ? G0 * s1[b] + fl * k * k * cs[b] : 0.); w.J[3 * i + b][3 * j + d] -= D; w.J[3 * j + b][3 * i + d] -= D; w.J[3 * i + b][3 * i + d] += D; w.J[3 * j + b][3 * j + d] += D; }
    }
    if (!field) continue;
    Jet X[3], Q[8], S2; for (int b = 0; b < 3; b++) { X[b] = {s0[b], {0, 0, 0}, s2[b]}; X[b].g[b] = s1[b]; } Jet xx = mul(X[0], X[0]), yy = mul(X[1], X[1]), zz = mul(X[2], X[2]), xy = mul(X[0], X[1]), yz = mul(X[1], X[2]), xz = mul(X[0], X[2]);
    for (int b = 0; b < 3; b++) Q[b] = X[b]; Q[3] = lin(r3, xy, 0, xy); Q[4] = lin(r3, yz, 0, yz); Q[5] = lin(r3, xz, 0, xz); Q[6] = lin(r3 / 2, xx, -r3 / 2, yy); S2 = lin(1, lin(1, xx, 1, yy), 1, zz); Q[7] = lin(1.5, zz, -.5, S2);
    for (int f = 0; f < NF; f++) {
      int q = FI[f]; Jet G{g[q], {be[q] * g[q] * s0[0], be[q] * g[q] * s0[1], be[q] * g[q] * s0[2]}, be[q] * g[q] * tl + sq(be[q]) * g[q] * ss};
      Jet gg = mul(mul(G, G), S2), g4 = mul(gg, S2); double A = P.fg[f][s], B = -2 * P.fv[f][s], D = -2 * P.ft[f][s]; a += A * G.v + B * gg.v + D * g4.v; la += 2 * (A * G.l + B * gg.l + D * g4.l);
      for (int b = 0; b < 3; b++) { double t = A * G.g[b] + B * gg.g[b] + D * g4.g[b]; ga[3 * i + b] += t; ga[3 * j + b] -= t; }
      for (int m = 0; m < 8; m++) {
        Jet h = mul(G, Q[m]); w.hv[n][f][m] = h.v; w.hl[n][f][m] = h.l; double sg = m < 3 ? -1 : 1; w.Z[i][s][f][m] += h.v; w.Z[j][s][f][m] += sg * h.v;
        for (int b = 0; b < 3; b++) { w.hg[n][f][b][m] = h.g[b]; w.DS[i][s][f][b][m] += h.g[b]; w.DS[j][s][f][b][m] -= sg * h.g[b]; }
      }
    }
  }
  if (field) {
    for (int i = 0; i < N; i++) for (int f = 0; f < NF; f++) for (int m = 0; m < 8; m++) {
      const double *q = m < 3 ? P.fv[f] : P.ft[f]; double z0 = w.Z[i][0][f][m], z1 = w.Z[i][1][f][m], w0 = 2 * (q[0] * z0 + q[2] * z1), w1 = 2 * (q[2] * z0 + q[1] * z1); w.W[i][0][f][m] = w0; w.W[i][1][f][m] = w1; a += .5 * (w0 * z0 + w1 * z1);
      for (int b = 0; b < 3; b++) { double d0 = w.DS[i][0][f][b][m], d1 = w.DS[i][1][f][b][m]; la += 2 * (q[0] * d0 * d0 + 2 * q[2] * d0 * d1 + q[1] * d1 * d1); }
    }
    n = 0;
    for (int i = 0; i < N; i++) for (int j = 0; j < i; j++, n++) { int s = (i < U) != (j < U); double t[3] = {0, 0, 0};
      for (int f = 0; f < NF; f++) for (int m = 0; m < 8; m++) { double q = w.W[i][s][f][m] + (m < 3 ? -1 : 1) * w.W[j][s][f][m], d = m < 3 ? P.fv[f][s] : P.ft[f][s]; la += 2 * q * w.hl[n][f][m]; for (int b = 0; b < 3; b++) { double g = w.hg[n][f][b][m]; t[b] += q * g; la += 4 * d * g * g; } }
      for (int b = 0; b < 3; b++) { ga[3 * i + b] += t[b]; ga[3 * j + b] -= t[b]; } }
  }
  { // shells of density waves
    double C[2][256], S[2][256]; rho(c, x, c.sh, c.nsh, C[0], S[0], 0, U); rho(c, x, c.sh, c.nsh, C[1], S[1], U, N); int nq = 0;
    double A[2][256], B[2][256];   // gradient of electron i in spin s: cos * A - sin * B, times q
    for (int q = 0; q < c.nsh; q++) { int i = c.shi[q]; double q2 = k * k * (sq(c.sh[3 * q]) + sq(c.sh[3 * q + 1]) + sq(c.sh[3 * q + 2])), cc = C[0][q] + C[1][q], cs = S[0][q] + S[1][q], dc = C[0][q] - C[1][q], ds = S[0][q] - S[1][q], p = i < 4 ? P.p[i] : 0, ps = i < 4 ? P.ps[i] : 0;
      double r = cc * cc + cs * cs - N, t = dc * dc + ds * ds - N; shr[i] += r; sht[i] += t; val += p * r + ps * t; lap -= 2 * q2 * (p * r + ps * t); a += P.fs[i] * r; la -= 2 * q2 * P.fs[i] * r; }
    // chain rule through the cap needs a first, so gradients are added below
    double cl = 1.5 * N / 14., z = 1 + std::pow(a / cl, 6), f = field ? a * std::pow(z, -1. / 6) : 0, f1 = field ? std::pow(z, -7. / 6) : 0, f2 = field ? -7 * std::pow(a / cl, 5) / cl * std::pow(z, -13. / 6) : 0;
    capf = f1; auto add = [&](double *G, int which) {
      for (int q = 0; q < c.nsh; q++) { int i = c.shi[q]; double p = which ? P.fs[i] : i < 4 ? P.p[i] : 0, ps = which || i > 3 ? 0 : P.ps[i], cc = C[0][q] + C[1][q], cs = S[0][q] + S[1][q], dc = C[0][q] - C[1][q], ds = S[0][q] - S[1][q]; for (int s = 0; s < 2; s++) { double g = s ? -1 : 1; A[s][q] = 2 * (p * cs + g * ps * ds); B[s][q] = 2 * (p * cc + g * ps * dc); } } nq = c.nsh; if (!which) while (nq && c.shi[nq - 1] > 3) nq--;
      for (int i = 0; i < N; i++) { int s = i >= U; double g[3] = {0, 0, 0}; for (int q = 0; q < nq; q++) { double t = k * (c.sh[3 * q] * x[3 * i] + c.sh[3 * q + 1] * x[3 * i + 1] + c.sh[3 * q + 2] * x[3 * i + 2]), h = std::cos(t) * A[s][q] - std::sin(t) * B[s][q]; for (int b = 0; b < 3; b++) g[b] += h * c.sh[3 * q + b]; } for (int b = 0; b < 3; b++) G[3 * i + b] += k * g[b]; } };
    add(gr, 0); if (field) { add(ga, 1); double t = 0; for (int i = 0; i < H; i++) { gr[i] += f1 * ga[i]; t += sq(ga[i]); } val += f; lap += f1 * la + f2 * t; }
  }
  // determinant at the moved positions
  bool pairing = P.orb[0] || P.orb[1] || P.orb[2]; int nq = c.norb; if (!pairing) while (c.oi[nq - 1] >= 0) nq--;
  for (auto *v : {&w.cu, &w.su, &w.cd, &w.sd}) v->resize(U * c.norb);
  for (int i = 0; i < U; i++) for (int q = 0; q < nq; q++) { double wt = q == 0 ? 1 : 2 * (c.oi[q] < 0 ? 1 : P.orb[c.oi[q]]), t = 0, s = 0; for (int b = 0; b < 3; b++) { t += c.orb[3 * q + b] * w.y[3 * i + b]; s += c.orb[3 * q + b] * w.y[3 * (i + U) + b]; } w.cu[i * nq + q] = wt * std::cos(t); w.su[i * nq + q] = wt * std::sin(t); w.cd[i * nq + q] = std::cos(s); w.sd[i * nq + q] = std::sin(s); }
  static const int ab[3][3] = {{0, 1, 2}, {1, 3, 4}, {2, 4, 5}};
  for (int i = 0; i < U; i++) for (int j = 0; j < U; j++) { double m = 0, g[3] = {0, 0, 0}, h[6] = {0, 0, 0, 0, 0, 0}; const double *cu = &w.cu[i * nq], *su = &w.su[i * nq], *cd = &w.cd[j * nq], *sd = &w.sd[j * nq];
    for (int q = 0; q < nq; q++) { double C = cu[q] * cd[q] + su[q] * sd[q], S = cu[q] * sd[q] - su[q] * cd[q]; const double *z = c.orb + 3 * q; m += C; for (int b = 0; b < 3; b++) g[b] += S * z[b]; h[0] -= C * z[0] * z[0]; h[1] -= C * z[0] * z[1]; h[2] -= C * z[0] * z[2]; h[3] -= C * z[1] * z[1]; h[4] -= C * z[1] * z[2]; h[5] -= C * z[2] * z[2]; }
    w.M[i][j] = m; for (int b = 0; b < 3; b++) w.Mg[b][i][j] = g[b]; for (int b = 0; b < 6; b++) w.Mh[b][i][j] = h[b]; }
  double ld, sg; inverse(w.M, w.B, ld, sg); val += ld;
  auto mm = [](const double (&A)[U][U], const double (&B)[U][U], double (&C)[U][U]) { std::memset(C, 0, sizeof C); for (int i = 0; i < U; i++) for (int l = 0; l < U; l++) { double z = A[i][l]; for (int j = 0; j < U; j++) C[i][j] += z * B[l][j]; } };
  for (int b = 0; b < 3; b++) { mm(w.Mg[b], w.B, w.MB[b]); mm(w.B, w.Mg[b], w.BM[b]); } if (pot) for (int b = 0; b < 3; b++) for (int d = 0; d < 3; d++) mm(w.MB[b], w.Mg[d], w.MBM[b][d]);
  for (int i = 0; i < U; i++) for (int b = 0; b < 3; b++) { w.Gy[3 * i + b] = w.MB[b][i][i]; w.Gy[3 * (i + U) + b] = -w.BM[b][i][i]; }
  if (pot) for (int i = 0; i < U; i++) for (int j = 0; j < U; j++) for (int b = 0; b < 3; b++) for (int d = 0; d < 3; d++) {
    w.Hy[3 * i + b][3 * j + d] = -w.MB[b][i][j] * w.MB[d][j][i]; w.Hy[3 * (i + U) + b][3 * (j + U) + d] = -w.BM[b][j][i] * w.BM[d][i][j]; double z = w.B[j][i] * (w.MBM[b][d][i][j] - w.Mh[ab[b][d]][i][j]); w.Hy[3 * i + b][3 * (j + U) + d] = z; w.Hy[3 * (j + U) + d][3 * i + b] = z; }
  if (pot) for (int i = 0; i < U; i++) for (int b = 0; b < 3; b++) for (int d = 0; d < 3; d++) { double z = 0, y = 0; for (int j = 0; j < U; j++) { z += w.B[j][i] * w.Mh[ab[b][d]][i][j]; y += w.B[i][j] * w.Mh[ab[b][d]][j][i]; } w.Hy[3 * i + b][3 * i + d] += z; w.Hy[3 * (i + U) + b][3 * (i + U) + d] += y; }
  { bool any = der != nullptr; for (double q : P.lift) any |= q != 0; if (any && c.ncl) { double t = lifted(c, P.lift, w, pot); val += std::log(std::fabs(t)); if (t < 0) sg = -sg; } }
  if (der) {   // everything is linear in its parameter except through the cap and the moved positions
    Par &d = *(Par *)der; std::memset(der, 0, sizeof(Par)); const double *G = w.Gy; int n = 0; for (int q = 0; q < c.ncl; q++) d.lift[q] = w.cls[q];
    for (int i = 0; i < 4; i++) { d.p[i] = shr[i]; d.ps[i] = sht[i]; } for (int i = 0; i < 8; i++) d.fs[i] = capf * shr[i]; d.f0 = capf;
    for (int i = 0; i < N; i++) for (int j = 0; j < i; j++, n++) { int s = (i < U) != (j < U); double s0[3], sn[3], tau = 0, gs = 0, gk = 0, ss = 0;
      for (int b = 0; b < 3; b++) { double e = k * (x[3 * i + b] - x[3 * j + b]), v = 1 - std::cos(e); sn[b] = std::sin(e); s0[b] = sn[b] * (1 + v / 3 + 2 * v * v / 15) / k; tau += v * (1 + v / 6 + 2 * v * v / 45); double z = G[3 * i + b] - G[3 * j + b]; gs += z * s0[b]; gk += z * k * sn[b]; ss += sq(s0[b]); } tau *= ik2;
      for (int q = 0; q < NW; q++) { double g = std::exp(be[q] * tau); d.u[q][s] += g; d.h[q][s] += g * gs; } d.flow[0] += (s ? -1 : 1) * gk; d.flow[1] += gk;
      for (int f = 0; f < NF; f++) { double g = std::exp(be[FI[f]] * tau); d.fg[f][s] += capf * g; d.fv[f][s] -= capf * 2 * g * g * ss; d.ft[f][s] -= capf * 2 * g * g * ss * ss; } }
    for (int i = 0; i < N; i++) for (int f = 0; f < NF; f++) for (int m = 0; m < 8; m++) { double *q = m < 3 ? d.fv[f] : d.ft[f], a = w.Z[i][0][f][m], b = w.Z[i][1][f][m]; q[0] += capf * a * a; q[1] += capf * b * b; q[2] += capf * 2 * a * b; }
    for (int q = 0; q < c.norb; q++) if (c.oi[q] >= 0) { double C[N], S[N]; for (int i = 0; i < N; i++) { double t = 0; for (int b = 0; b < 3; b++) t += c.orb[3 * q + b] * w.y[3 * i + b]; C[i] = std::cos(t); S[i] = std::sin(t); } double t = 0; for (int i = 0; i < U; i++) for (int j = 0; j < U; j++) t += w.B[j][i] * (C[i] * C[j + U] + S[i] * S[j + U]); d.orb[c.oi[q]] += 2 * t; }
  }
  if (pot) { std::memset(w.JJ, 0, sizeof w.JJ); for (int i = 0; i < H; i++) for (int l = 0; l < H; l++) { double z = w.J[i][l]; for (int j = 0; j < H; j++) w.JJ[i][j] += z * w.J[l][j]; }
  double t = 0; for (int i = 0; i < H; i++) { for (int j = 0; j < H; j++) t += w.Hy[i][j] * w.JJ[i][j]; t += w.Gy[i] * w.ly[i]; } lap += t; }
  for (int i = 0; i < H; i++) { double z = 0; for (int j = 0; j < H; j++) z += w.J[i][j] * w.Gy[j]; gr[i] += z; }
  double g2 = 0; for (int i = 0; i < H; i++) g2 += sq(gr[i]);
  if (pot) { double C[1024], S[1024]; rho(c, x, c.vw, c.nvw, C, S, 0, N); double z = 0; for (int q = 0; q < c.nvw; q++) z += c.vc[q] * (C[q] * C[q] + S[q] * S[q]); V = 1e6 / N / c.rs * (V + .5 * z + c.v0); }
  o.val = val; o.sign = sg; o.lap = lap; o.V = V; o.g2 = g2; o.E = V - c.K * (lap + g2); return o;
}
// the factor: A read half of time S along the drift path of the softened state.  D = (S, w, m, c, a0)
static double factor(const Cell &c, const Par &P, const double *D, const double *x, Work &w) {
  double g[H], y[H]; std::copy(x, x + H, y);
  if (D[0] > 0) { local(c, P, x, D[4], g, w, false); double t = 4 * c.K * D[0] / 2; for (int i = 0; i < N; i++) { double v = sq(g[3 * i]) + sq(g[3 * i + 1]) + sq(g[3 * i + 2]), f = t / (1 + std::sqrt(1 + t * v)); for (int b = 0; b < 3; b++) y[3 * i + b] += f * g[3 * i + b]; } }
  Out o = local(c, P, y, D[4], g, w); return D[1] * std::tanh((o.E - D[2]) / (1 + o.g2 / D[3]) / D[1]);
}
extern "C" {
void evaluate(const Cell *c, const double *p, double a0, long m, const double *x, double *o, double *g) {
#pragma omp parallel
  { auto *w = new Work;
#pragma omp for schedule(dynamic, 16)
    for (long i = 0; i < m; i++) { Out q = local(*c, *(const Par *)p, x + i * H, a0, g + i * H, *w); std::memcpy(o + 6 * i, &q, sizeof q); }
    delete w; }
}
void derivs(const Cell *c, const double *p, long m, const double *x, double *o) {
#pragma omp parallel
  { auto *w = new Work; double g[H];
#pragma omp for schedule(dynamic, 16)
    for (long i = 0; i < m; i++) local(*c, *(const Par *)p, x + i * H, 0, g, *w, false, o + i * (sizeof(Par) / 8));
    delete w; }
}
// A, |grad A|^2 (all directions, or nd random orthonormal ones scaled up), and with nd = 0 also the Laplacian of A and grad A . grad log psi_front
void factors(const Cell *c, const double *p, const double *front, const double *D, long m, const double *x, int nd, double h, long seed, double *o, double *ga) {
#pragma omp parallel
  { auto *w = new Work;
#pragma omp for schedule(dynamic, 1)
    for (long i = 0; i < m; i++) {
      const Par &P = *(const Par *)p; double y[H], dir[H], g[H]; const double *z = x + i * H; double A = factor(*c, P, D, z, *w), s = 0, l = 0, gg = 0; std::mt19937_64 r(seed + i); std::normal_distribution<double> n; std::vector<double> q; if (!nd) local(*c, *(const Par *)front, z, 0, g, *w);
      for (int d = 0; d < (nd ? nd : H); d++) {
        if (nd) { for (double &v : dir) v = n(r); for (int e = 0; e < d; e++) { double t = 0; for (int b = 0; b < H; b++) t += dir[b] * q[e * H + b]; for (int b = 0; b < H; b++) dir[b] -= t * q[e * H + b]; } double t = 0; for (double v : dir) t += v * v; for (double &v : dir) v /= std::sqrt(t); q.insert(q.end(), dir, dir + H); }
        else { std::fill(dir, dir + H, 0.); dir[d] = 1; }
        for (int b = 0; b < H; b++) y[b] = z[b] + h * dir[b]; double a = factor(*c, P, D, y, *w); for (int b = 0; b < H; b++) y[b] = z[b] - h * dir[b]; double e = factor(*c, P, D, y, *w); s += sq((a - e) / (2 * h)); l += (a + e - 2 * A) / (h * h); if (ga && !nd) ga[i * H + d] = (a - e) / (2 * h); if (!nd) gg += (a - e) / (2 * h) * g[d];
      }
      o[4 * i] = A; o[4 * i + 1] = nd ? s * H / nd : s; o[4 * i + 2] = l; o[4 * i + 3] = gg;
    }
    delete w; }
}
// Langevin moves with psi_front^2 (1 + guide |grad log psi|^2), which visits the zeros more often when guide > 0; with T > 0 each block of `thin` moves is accepted or rejected as one with exp(-2 T dA), A built from `p`
void sample(const Cell *c, const double *front, const double *p, const double *D, double T, long m, long seed, int burn, int draws, int thin, double tau, double guide, double *x, double *xs, double *acc) {
#pragma omp parallel
  { auto *w = new Work;
#pragma omp for schedule(dynamic, 1)
    for (long i = 0; i < m; i++) {
      const Par &F = *(const Par *)front; std::mt19937_64 r(seed * 1000003 + i); std::normal_distribution<double> n; std::uniform_real_distribution<double> u; double *z = x + i * H, g[H], y[H], gy[H], mean[H]; double A = T > 0 ? factor(*c, *(const Par *)p, D, z, *w) : 0, na = 0, nb = 0; std::vector<double> keep(H);
      Out o = local(*c, F, z, 0, g, *w, false); auto near = [&](const Out &q) { return guide > 0 ? std::log1p(guide * q.g2) : 0.; }; auto lim = [&](const double *g, int i) { return 2 * tau / (1 + std::sqrt(1 + 4 * tau * (sq(g[3 * i]) + sq(g[3 * i + 1]) + sq(g[3 * i + 2])))); };
      for (int b = 0; b < burn + draws; b++) {
        std::copy(z, z + H, keep.begin()); Out old = o; double og[H]; std::copy(g, g + H, og);
        for (int t = 0; t < thin; t++) {
          double f = 0, e = 0; for (int j = 0; j < N; j++) { double l = lim(g, j); for (int a = 0; a < 3; a++) { int q = 3 * j + a; double d = std::sqrt(tau) * n(r); y[q] = z[q] + l * g[q] + d; f += d * d; } }
          Out q = local(*c, F, y, 0, gy, *w, false); for (int j = 0; j < N; j++) { double l = lim(gy, j); for (int a = 0; a < 3; a++) { int s = 3 * j + a; e += sq(z[s] - y[s] - l * gy[s]); } }
          if (std::log(u(r)) < 2 * (q.val - o.val) + near(q) - near(o) + (f - e) / (2 * tau)) { std::copy(y, y + H, z); std::copy(gy, gy + H, g); o = q; na++; }
        }
        if (T > 0) { double B = factor(*c, *(const Par *)p, D, z, *w); if (std::log(u(r)) < -2 * T * (B - A)) { A = B; nb++; } else { std::copy(keep.begin(), keep.end(), z); std::copy(og, og + H, g); o = old; } }
        if (b >= burn) std::copy(z, z + H, xs + ((long)i * draws + b - burn) * H);
      }
      acc[2 * i] = na / thin / (burn + draws); acc[2 * i + 1] = nb / (burn + draws);
    }
    delete w; }
}
int sizes(int i) { return i == 0 ? sizeof(Par) / 8 : i == 1 ? sizeof(Cell) : N; }
}
