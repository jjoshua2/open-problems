// Soft-mode matrices of a projected pair state by sampling |psi|^2.
// u(x) = (1, q_1..q_nb [local bond operators], s_1..s_N [Sz]);  accumulates G0 = <u u^T>, G1 = <u (Hu)^T>, G2 = <Hu (Hu)^T> per block,
// where (Hu)(x) = sum_x' H(x,x') u(x') psi(x')/psi(x).  Bond ops connect only to {1,q}; Sz only to Sz.
#include "pair_state.hpp"
// all bond ratios psi(x_b' after x -> x_ij) / psi(x_ij), same algebra as State::elx
static void qx(const State &S, const int *bi, const int *bj, int nb, int i, int j, double *out) {
  int N = S.N; const double *mj = S.blk(j); int ci = 2 * S.slot[i]; double q0 = mj[ci], q1 = mj[ci + 1], q2 = mj[N + ci], q3 = mj[N + ci + 1], d = 1 / (q0 * q3 - q1 * q2), i0 = q3 * d, i1 = -q1 * d, i2 = -q2 * d, i3 = q0 * d;
  for (int b = 0; b < nb; b++) { int p = bi[b], q = bj[b]; int sp = p == i ? -1 : p == j ? 1 : S.spin[p], sq = q == i ? -1 : q == j ? 1 : S.spin[q];
    if (sp == sq) { out[b] = .25; continue; } if (sp < 0) std::swap(p, q); double e;
    if (p == j && q == i) e = d;
    else if (q == i) { const double *g = mj + 2 * S.slot[p]; e = -(g[0] * g[N + 1] - g[1] * g[N]) * d; }
    else if (p == j) { const double *h = S.blk(q) + ci; e = -(h[0] * h[N + 1] - h[1] * h[N]) * d; }
    else { const double *h = S.blk(q), *g = mj + 2 * S.slot[p]; int cp = 2 * S.slot[p]; double a0 = h[ci] * i0 + h[ci + 1] * i2, a1 = h[ci] * i1 + h[ci + 1] * i3, b0 = h[N + ci] * i0 + h[N + ci + 1] * i2, b1 = h[N + ci] * i1 + h[N + ci + 1] * i3;
      double e0 = h[cp] - a0 * g[0] - a1 * g[N], e1 = h[cp + 1] - a0 * g[1] - a1 * g[N + 1], e2 = h[N + cp] - b0 * g[0] - b1 * g[N], e3 = h[N + cp + 1] - b0 * g[1] - b1 * g[N + 1]; e = e0 * e3 - e1 * e2; }
    out[b] = -.25 - .5 * e; }
}
static void local(const State &S, int nb, const int *bi, const int *bj, const double *J, double *u, double *h, double *tmp) {
  int N = S.N, K = 1 + nb + N; u[0] = 1;
  for (int b = 0; b < nb; b++) { int i = bi[b], j = bj[b]; if (S.spin[i] == S.spin[j]) u[1 + b] = .25; else { if (S.spin[i] < 0) std::swap(i, j); u[1 + b] = -.25 + .5 * S.ratio(i, j); } }
  for (int i = 0; i < N; i++) u[1 + nb + i] = .5 * S.spin[i];
  double dg = 0; std::fill(h, h + K, 0.);
  for (int b = 0; b < nb; b++) { if (J[b] == 0) continue; int i = bi[b], j = bj[b]; if (S.spin[i] == S.spin[j]) { dg += J[b] / 4; continue; } dg -= J[b] / 4; if (S.spin[i] < 0) std::swap(i, j);
    double r = .5 * J[b] * S.ratio(i, j); qx(S, bi, bj, nb, i, j, tmp); h[0] += r; for (int c = 0; c < nb; c++) h[1 + c] += r * tmp[c];
    for (int k = 0; k < N; k++) h[1 + nb + k] += r * u[1 + nb + k]; h[1 + nb + i] -= r; h[1 + nb + j] += r; }
  for (int k = 0; k < K; k++) h[k] += dg * u[k];
}
extern "C" {
// G0, G1: chains x K x K sums over count samples; x: starting configurations.  exact = 1: x lists configurations with weights wt instead of sampling.
void soft(int N, int nb, const int *bi, const int *bj, const double *J, const double *f, int chains, long seed, int burn, int count, int thin, int *x, double *G0, double *G1, double *G2) {
  Lat L{N, N / 2, nb, bi, bj, J, f}; Par P{0, 0, 1, 2}; int K = 1 + nb + N;
#pragma omp parallel for schedule(dynamic, 1)
  for (int c = 0; c < chains; c++) { Rng r(seed * 1000003L + c); State S(L); S.set(x + size_t(c) * N); double F = 1; vector<double> u(K), h(K), t(nb); double *g0 = G0 + size_t(c) * K * K, *g1 = G1 + size_t(c) * K * K, *g2 = G2 + size_t(c) * K * K; std::fill(g2, g2 + size_t(K) * K, 0.); std::fill(g0, g0 + size_t(K) * K, 0.); std::fill(g1, g1 + size_t(K) * K, 0.);
    for (int sw = -burn; sw < count * thin; sw++) { if ((sw & 7) == 0) { vector<int> y(S.spin); S.set(y.data()); } sweep(S, P, false, F, r);
      if (sw >= 0 && sw % thin == thin - 1) { local(S, nb, bi, bj, J, u.data(), h.data(), t.data()); int A = 1 + nb;
        for (int a = 0; a < A; a++) for (int b = 0; b < A; b++) { g0[size_t(a) * K + b] += u[a] * u[b]; g1[size_t(a) * K + b] += u[a] * h[b]; g2[size_t(a) * K + b] += h[a] * h[b]; }
        for (int a = A; a < K; a++) for (int b = A; b < K; b++) { g0[size_t(a) * K + b] += u[a] * u[b]; g1[size_t(a) * K + b] += u[a] * h[b]; g2[size_t(a) * K + b] += h[a] * h[b]; } } }
    std::copy(S.spin.begin(), S.spin.end(), x + size_t(c) * N); }
}
void soft_local(int N, int nb, const int *bi, const int *bj, const double *J, const double *f, int ns, const int *x, double *lg, double *U, double *H) {
  Lat L{N, N / 2, nb, bi, bj, J, f}; int K = 1 + nb + N;
#pragma omp parallel for
  for (int s = 0; s < ns; s++) { State S(L); S.set(x + size_t(s) * N); vector<double> t(nb); lg[s] = S.lg; local(S, nb, bi, bj, J, U + size_t(s) * K, H + size_t(s) * K, t.data()); }
}
}
extern "C" void dressed(int N, int nb, const int *bi, const int *bj, const double *J, const double *f, const double *tw, int ns, const int *x, double *R) {
  // full ratios of psi F for every bond exchange: R[s*nb + b] = psi(x_b) F(x_b) / (psi(x) F(x)), 0 for parallel spins
  Lat L{N, N / 2, nb, bi, bj, J, f}; Par P{tw[0], tw[1], tw[2], tw[3]};
#pragma omp parallel for schedule(dynamic, 8)
  for (int s = 0; s < ns; s++) { State S(L); S.set(x + size_t(s) * N); double F = P.F(S.el()); for (int b = 0; b < nb; b++) { int i = bi[b], j = bj[b]; double &o = R[size_t(s) * nb + b]; o = 0; if (S.spin[i] == S.spin[j]) continue; if (S.spin[i] < 0) std::swap(i, j); o = S.ratio(i, j) * P.F(S.elx(i, j)) / F; } }
}
