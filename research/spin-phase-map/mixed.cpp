// Several versions of one pair state added up: Psi(x) = sum_g phi(x o g), (x o g)_i = x_{g(i)}, phi(x) = (-1)^(sum of up sites) det f(up, down) with both lists sorted (the spin amplitude).
// Factor of the mixture's own local energy:  F(E, R) of pair.cpp with E = sum a_g E_g / sum a_g  and  R = (sum a_g^2 R_g / sum a_g^2) (sum |a_g| / sum a_g)^2, a_g = phi(x o g).
// R is that of one version when all agree, and grows without bound where the versions cancel, so Psi F stays finite there.
#include PAIR_CPP
struct Mix {
  const Lat &L; int N, ng; vector<int> gi; vector<State> S; vector<double> a;
  Mix(const Lat &l, int ng, const int *g) : L(l), N(l.N), ng(ng), gi(size_t(ng) * l.N), S(ng, State(l)), a(ng) { for (int k = 0; k < ng; k++) for (int i = 0; i < N; i++) gi[size_t(k) * N + g[size_t(k) * N + i]] = i; }
  int at(int k, int s) const { return gi[size_t(k) * N + s]; }
  void set(const int *x) { vector<int> y(N); vector<double> l(ng); for (int k = 0; k < ng; k++) { int par = 0; for (int s = 0; s < N; s++) { y[at(k, s)] = x[s]; if (x[s] > 0) par ^= at(k, s) & 1; } S[k].set(y.data()); a[k] = S[k].sg * (par ? -1 : 1); l[k] = S[k].lg; } double m = *std::max_element(l.begin(), l.end()); for (int k = 0; k < ng; k++) a[k] *= std::exp(l[k] - m); }
  double psi() const { double s = 0; for (double v : a) s += v; return s; }
  Obs join(const double *b, const Obs *o) const { double s = 0, u = 0, w = 0, e = 0, r = 0; for (int k = 0; k < ng; k++) { s += b[k]; u += std::fabs(b[k]); w += b[k] * b[k]; e += b[k] * o[k].E; r += b[k] * b[k] * o[k].R; } return Obs{e / s, r / w * (u / s) * (u / s)}; }
  Obs el() const { vector<Obs> o(ng); for (int k = 0; k < ng; k++) o[k] = S[k].el(); return join(a.data(), o.data()); }
  double moved(int i, int j, double *b) const { double s = 0; for (int k = 0; k < ng; k++) s += b[k] = a[k] * S[k].ratio(at(k, i), at(k, j)); return s; }
  Obs elx(int i, int j, const double *b) const { vector<Obs> o(ng); for (int k = 0; k < ng; k++) o[k] = S[k].elx(at(k, i), at(k, j)); return join(b, o.data()); }
  void swap(int i, int j, const double *b) { for (int k = 0; k < ng; k++) { S[k].swap(at(k, i), at(k, j)); a[k] = b[k]; } }
};
extern "C" {
// amplitudes (scaled to the largest log) and energies of each version: o = log|phi_g|, sign, E_g
void versions(int N, int nb, const int *bi, const int *bj, const double *J, const double *f, int ng, const int *g, int ns, const int *x, double *o) {
  Lat L{N, N / 2, nb, bi, bj, J, f};
#pragma omp parallel for schedule(static)
  for (int s = 0; s < ns; s++) { Mix M(L, ng, g); M.set(x + size_t(s) * N); for (int k = 0; k < ng; k++) { double *q = o + (size_t(s) * ng + k) * 3; q[0] = M.S[k].lg; q[1] = M.a[k] < 0 ? -1 : 1; q[2] = M.S[k].el().E; } }
}
// as run() of pair.cpp, for Psi (tw[0] = 0) or Psi F.  out per sample: E, R, F, local energy of Psi F
void runmix(int N, int nb, const int *bi, const int *bj, const double *J, const double *f, int ng, const int *g, const double *tw, int chains, long seed, int burn, int count, int thin, int full, int *x, double *out, int *xs, double *acc) {
  Lat L{N, N / 2, nb, bi, bj, J, f}; Par P{tw[0], tw[1], tw[2], tw[3]}; bool dress = tw[0] != 0;
#pragma omp parallel for schedule(dynamic, 1)
  for (int c = 0; c < chains; c++) {
    Rng r(seed * 1000003L + c); Mix M(L, ng, g); vector<int> X(x + size_t(c) * N, x + size_t(c + 1) * N); M.set(X.data()); double F = P.F(M.el()); long na = 0; vector<double> b(ng);
    for (int sw = -burn; sw < count * thin; sw++) {
      if ((sw & 7) == 0) { M.set(X.data()); F = P.F(M.el()); }
      for (int k = 0; k < N; k++) { int i, j; if (r() < .2) { i = int(r() * N); j = int(r() * N); } else { int q = int(r() * nb); i = bi[q]; j = bj[q]; } if (X[i] == X[j]) continue; if (X[i] < 0) std::swap(i, j);
        double w = M.moved(i, j, b.data()) / M.psi(), F2 = 1; if (w * w < r()) continue; if (dress) { F2 = P.F(M.elx(i, j, b.data())); double z = F2 / F; if (!(z * z >= r())) continue; }
        M.swap(i, j, b.data()); X[i] = -1; X[j] = 1; F = F2; na++; }
      if (sw >= 0 && sw % thin == thin - 1) { size_t s = size_t(c) * count + sw / thin; double *o = out + s * 4; Obs e = M.el(); double F1 = P.F(e), p0 = M.psi(); o[0] = e.E; o[1] = e.R; o[2] = F1; o[3] = 0; std::copy(X.begin(), X.end(), xs + s * N);
        if (full) for (int q = 0; q < nb; q++) { int i = bi[q], j = bj[q]; if (X[i] == X[j]) { o[3] += J[q] / 4; continue; } if (X[i] < 0) std::swap(i, j); double w = M.moved(i, j, b.data()) / p0; o[3] += .5 * J[q] * w * P.F(M.elx(i, j, b.data())) / F1 - J[q] / 4; } }
    }
    std::copy(X.begin(), X.end(), x + size_t(c) * N); acc[c] = double(na) / (double(N) * (burn + count * thin));
  }
}
}
