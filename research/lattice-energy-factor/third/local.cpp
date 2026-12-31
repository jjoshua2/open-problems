// Per bond: h_b = J_b r_b / 2 of a configuration and of all its neighbours, with E_L, R, W.  Everything that a factor of local energies needs.
#include "../second/pair.cpp"
extern "C" void table3(int N, int nb, const int *bi, const int *bj, const double *J, const double *f, const int *ptr, const int *idx, int ns, const int *x, double *o, float *H) {
  Lat L{N, N / 2, nb, bi, bj, J, f}; Near nr{ptr, idx};
#pragma omp parallel for schedule(dynamic, 1)
  for (int s = 0; s < ns; s++) { State S(L), A(L); vector<double> h(nb), h0(nb); S.set(x + size_t(s) * N); double *q = o + size_t(s) * (nb + 1) * 4; float *g = H + size_t(s) * (nb + 1) * nb; Obs2 e = obs2(S, nr, h0); q[4 * nb] = e.E; q[4 * nb + 1] = e.R; q[4 * nb + 2] = e.W; q[4 * nb + 3] = 0; for (int c = 0; c < nb; c++) g[size_t(nb) * nb + c] = float(h0[c]);
    for (int b = 0; b < nb; b++, q += 4, g += nb) { q[0] = q[1] = q[2] = q[3] = 0; std::fill(g, g + nb, 0.f); int i = bi[b], j = bj[b]; if (S.spin[i] == S.spin[j]) continue; if (S.spin[i] < 0) std::swap(i, j); A.assign(S); A.swap(i, j); e = obs2(A, nr, h); q[0] = e.E; q[1] = e.R; q[2] = e.W; q[3] = h0[b]; for (int c = 0; c < nb; c++) g[c] = float(h[c]); } }
}
// The third term of imaginary time, K = sum_b h_b [W(x_b) - W(x) + (E_b - E)^2]:  log psi(tau) = log psi - tau E + tau^2/2 W - tau^3/6 K.  o: ns x (nb + 1) x 5 = E, R, W, h_b, K
static double third(const State &S, const Obs2 &e, const vector<double> &h, const Near &nr, State &A, vector<double> &h1) {
  const Lat &L = S.L; double K = 0; for (int b = 0; b < L.nb; b++) { if (S.spin[L.bi[b]] == S.spin[L.bj[b]]) continue; int i = L.bi[b], j = L.bj[b]; if (S.spin[i] < 0) std::swap(i, j); A.assign(S); A.swap(i, j); Obs2 g = obs2(A, nr, h1); K += h[b] * (g.W - e.W + (g.E - e.E) * (g.E - e.E)); } return K;
}
extern "C" void table4(int N, int nb, const int *bi, const int *bj, const double *J, const double *f, const int *ptr, const int *idx, int ns, const int *x, double *o) {
  Lat L{N, N / 2, nb, bi, bj, J, f}; Near nr{ptr, idx};
#pragma omp parallel for schedule(dynamic, 1)
  for (int s = 0; s < ns; s++) { State S(L), A(L), B(L); vector<double> h(nb), h0(nb), h1(nb); S.set(x + size_t(s) * N); double *q = o + size_t(s) * (nb + 1) * 5; Obs2 e = obs2(S, nr, h0); q[5 * nb] = e.E; q[5 * nb + 1] = e.R; q[5 * nb + 2] = e.W; q[5 * nb + 3] = 0; q[5 * nb + 4] = third(S, e, h0, nr, B, h1);
    for (int b = 0; b < nb; b++, q += 5) { std::fill(q, q + 5, 0.); int i = bi[b], j = bj[b]; if (S.spin[i] == S.spin[j]) continue; if (S.spin[i] < 0) std::swap(i, j); A.assign(S); A.swap(i, j); e = obs2(A, nr, h); q[0] = e.E; q[1] = e.R; q[2] = e.W; q[3] = h0[b]; q[4] = third(A, e, h, nr, B, h1); } }
}
